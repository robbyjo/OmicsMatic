# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify archived synthetic Seurat captures against the packaged CLI and exact subset counts."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path

ARCHIVE = Path(__file__).resolve().parents[1] / "seurat-differential-development" / "controls.zip"
ARCHIVE_SHA256 = "3150435ceda05c2322c8ab2e25ed6fd510262d78162918852021dc24a2375b88"
EXAMPLE = "build/seurat-differential-example-"
BASE = "build/literature-review/signac-runtime/"
MATRIX = BASE + "differential-workflow-matrix-2/windows-java21-"
EXTENDED = BASE + "differential-extended-workflow-1/windows-java21-"
FORGED = BASE + "differential-integrity-1/coordinated-probabilities-TEST-ONLY-NOT-A-SCIENTIFIC-RESULT"
# name, archive directory, published rows, raw rows, expected verification
CASES = [
    ("paired", EXAMPLE + "paired", 100, 100, "exact"),
    ("count-means", EXAMPLE + "count-means", 120, 120, "exact"),
    ("supplied-data", MATRIX + "pair_wilcox-结果", 100, 100, "exact"),
    ("counts-test-data-means", MATRIX + "pair_wilcox_counts-结果", 120, 120, "exact"),
    ("scale-means", EXTENDED + "pair_scale_means-结果", 113, 113, "exact"),
    ("selected", EXTENDED + "pair_selected-结果", 3, 3, "exact"),
    ("all", MATRIX + "all_wilcox-结果", 141, 142, "exact"),
    ("all-threshold", EXTENDED + "all_raw_p_return-结果", 31, 142, "exact"),
    ("logistic", EXAMPLE + "paired-lr", 100, 100, "LR"),
    ("sampled", EXTENDED + "pair_sampled_wilcox-结果", 100, 100, "sampled"),
    ("coordinated-forgery", FORGED, 100, 100, "reject"),
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def restore(archive, index, prefix, target):
    """Read only content-addressed objects. Never use ZIP filenames as extraction paths."""
    target.mkdir()
    hashes = {}
    for key, pin in index.items():
        if not key.startswith(prefix + "/"):
            continue
        relative = key[len(prefix) + 1:]
        parts = relative.split("/")
        require(all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", part) for part in parts),
                f"Unsafe capture member {key}")
        digest = pin["sha256"]
        require(re.fullmatch("[0-9a-f]{64}", digest), f"Bad object key for {key}")
        content = archive.read("objects/" + digest)
        require(len(content) == pin["bytes"] and hashlib.sha256(content).hexdigest() == digest,
                f"Wrong archive object for {key}")
        path = target.joinpath(*parts)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(content)
        hashes[relative] = digest
    seal = json.loads((target / "capture-files.json").read_bytes())
    require(seal["files"] == {k: v for k, v in hashes.items() if k != "capture-files.json"},
            f"{prefix} has inconsistent capture hashes")
    require(json.loads((target / "verify-request.json").read_bytes()) ==
            {"analysis": ".", "mode": "VERIFY", "schema_version": 1}, "Expected a local VERIFY request")
    return hashes


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def probability(values, n):
    """Two-sided exact test on 2 × pooled midranks, conditioning on the observed ties."""
    ranks = [0] * len(values)
    start = 0
    for _, tied in itertools.groupby(sorted(range(len(values)), key=values.__getitem__), key=values.__getitem__):
        group = list(tied)
        for i in group:
            ranks[i] = 2 * start + len(group) + 1
        start += len(group)
    observed = sum(ranks[:n])
    subsets = [{} for _ in range(n + 1)]
    subsets[0][0] = 1
    for j, score in enumerate(ranks):
        for size in range(min(n, j + 1), 0, -1):
            dest = subsets[size]
            for subtotal, count in subsets[size - 1].items():
                dest[subtotal + score] = dest.get(subtotal + score, 0) + count
    total = math.comb(len(ranks), n)
    require(sum(subsets[n].values()) == total, "Incomplete exact rank distribution")
    lower = sum(count for score, count in subsets[n].items() if score <= observed)
    upper = sum(count for score, count in subsets[n].items() if score >= observed)
    # In R 4.6.1 the tied upper tail subtracts the strict CDF from one.
    # This matters for probabilities near 1e-9 and for marker ordering.
    if len(set(ranks)) != len(ranks):
        return min(1.0, 2 * lower / total, 2 * (1 - (total - upper) / total))
    return min(1.0, 2 * min(lower, upper) / total)


def independent(worker, params, markers, forged):
    """Small archived fixtures only. Use the saved test layer and all pre-threshold rows."""
    meta = rows(worker / "metadata.tsv")
    matrix = (worker / (params["test_slot"] + ".mtx")).read_text(encoding="utf-8").splitlines()
    genes, cells, entries = map(int, matrix[1].split())
    require((genes, cells) == (120, 36) and cells == len(meta) and len(matrix) == entries + 2,
            "Unexpected dimensions for synthetic control")
    data = [[0.0] * cells for _ in range(genes)]
    for line in matrix[2:]:
        i, j, value = line.split()
        data[int(i) - 1][int(j) - 1] = float(value)
    contrasts = {}
    for group in params["groups"]:
        a, b = ([i for i, item in enumerate(meta) if item["group_index"] in group[side]]
                for side in ("numerator_groups", "denominator_groups"))
        require(len(a) == 12 and len(b) in (12, 24), "Unexpected groups")
        contrasts[group["code"]] = (a + b, len(a))
    max_error = 0.0
    differences = []
    for row in markers:
        indices, n = contrasts[row["contrast"]]
        values = data[int(row["feature"][1:]) - 1]
        p = probability([values[i] for i in indices], n)
        actual, adjusted = float(row["p_value"]), float(row["p_adj"])
        if not (math.isclose(p, actual, rel_tol=1e-9) and
                math.isclose(min(1, genes * p), adjusted, rel_tol=1e-9)):
            differences.append(row["feature"])
        max_error = max(max_error, abs(p - actual))
    require(differences == (["f19"] if forged else []), f"Unexpected probability differences {differences}")
    return {"max_absolute_raw_error": max_error, "discrepant_features": differences}


def verify(java, jar, folder, case, pins):
    name, source, published, raw, kind = case
    worker = folder / "worker"
    params = json.loads((worker / "parameters.json").read_bytes())
    state = json.loads((folder / "analysis-status.json").read_bytes())
    require(state["results_admitted"] is True and state["complete_comparison_set"] is True,
            f"{name} needs a complete archived capture")
    require(params["test"] == ("LR" if kind == "LR" else "wilcox") and
            params["max_cells_per_group"] == (6 if kind == "sampled" else "Inf"), f"{name} test settings")
    markers = rows(worker / "raw-group-markers.tsv")
    require(len(markers) == raw and len(rows(folder / "markers.tsv")) == published and
            len(rows(worker / "markers.tsv")) == published, f"{name} marker count")
    record = dict(name=name, archive_directory=source, raw_rows=raw, published_rows=published,
                  capture_sha256=pins["capture-files.json"], markers_sha256=pins["markers.tsv"],
                  raw_markers_sha256=pins["worker/raw-group-markers.tsv"])
    if kind in ("exact", "reject"):
        record["independent"] = independent(worker, params, markers, kind == "reject")
    result = subprocess.run([java, "-Xmx768m", "-jar", str(jar), "signac-tools", "--workflow", "markers",
                             "--request", str(folder / "verify-request.json")],
                            cwd=folder.parent, stdin=subprocess.DEVNULL, capture_output=True, timeout=120)
    out = result.stdout.decode("utf-8", errors="replace")
    err = result.stderr.decode("utf-8", errors="replace")
    context = f"{name} exit {result.returncode}\n{out}\n{err}"
    record["exit_code"] = result.returncode
    counts = re.findall(r"\bnative_wilcoxon_rows=(\d+)\b", out)
    if kind == "reject":
        require(result.returncode == 2 and not counts and re.search(
            r"FAIL2[^\r\n]*Wilcoxon[^\r\n]*probability", err, re.I), context)
        record["outcome"] = "rejected coordinated Wilcoxon probability forgery"
    else:
        expected = raw if kind == "exact" else 0
        require(result.returncode == 0 and counts == [str(expected)], context)
        record["native_wilcoxon_rows"] = expected
        record["outcome"] = "verified" if expected else "structural verification only"
    require({p.relative_to(folder).as_posix(): sha(p) for p in folder.rglob("*") if p.is_file()} == pins,
            f"{name} verification changed capture files")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        parser.error("--out must be a new file")
    executable = shutil.which(args.java)
    if not executable:
        parser.error("--java must identify an available Java executable")
    java = str(Path(executable).resolve(strict=True))
    jar = args.jar.resolve(strict=True)
    require(sha(ARCHIVE) == ARCHIVE_SHA256, "Wrong Seurat controls.zip SHA-256")
    jar_hash = sha(jar)
    require(math.isclose(probability([0, 2, 1, 1, 1, 1, 1, 2], 2), 13 / 14, rel_tol=1e-14),
            "Asymmetric tied distribution must use the smaller inclusive tail")
    results = []
    with tempfile.TemporaryDirectory(prefix="seurat-verify-") as tmp, zipfile.ZipFile(ARCHIVE) as archive:
        index = json.loads(archive.read("logical-files.json"))["files"]
        for case in CASES:
            folder = Path(tmp) / case[0]
            pins = restore(archive, index, case[1], folder)
            results.append(verify(java, jar, folder, case, pins))
    require(sha(ARCHIVE) == ARCHIVE_SHA256 and sha(jar) == jar_hash, "Archive or JAR changed during verification")
    total = sum(r.get("native_wilcoxon_rows", 0) for r in results)
    report = {"scope": "Synthetic Seurat 5.6.0 base R 4.6.1 controls. No biological inference or R execution.",
              "archive_sha256": ARCHIVE_SHA256, "verifier_sha256": sha(Path(__file__)),
              "jar_sha256": jar_hash, "native_wilcoxon_rows": total,
              "captures": results}
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")
    print(f"Verified {len(results) - 1} genuine captures, {total} native Wilcoxon rows and one rejection.")


if __name__ == "__main__":
    main()
