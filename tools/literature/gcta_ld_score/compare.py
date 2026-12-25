# SPDX-License-Identifier: GPL-3.0-or-later
"""Check additive LD scores against saved Windows/Linux and fresh Windows GCTA 1.94.1 runs."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import zipfile

CAPTURES = "docs/literature/gcta-workflow-development/evidence.zip"
PINS = {
    CAPTURES: "1e0a42aaa913df376ed20ff1e6b62cab3d88eaa076c7ca35d9a34cd822e97360",
    "gcta": "2529bccb2f685332f115726c3cb2bf8cab91f12ae3344a991e3a52d751bdb07e",
    "libomp.dll": "ee9ce7570217bbccf87d569eb06e71fe9ec246899d2b2fe4fd918215e29e1c79",
}


def check(test, message):
    if not test:
        raise ValueError(message)


def pinned(path, key):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    check(digest == PINS[key], f"Unexpected hash for {key}")
    return path


def run(folder, label, *command):
    with (folder / (label + ".log")).open("xb") as log:
        completed = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT)
    check(completed.returncode == 0, f"{label} failed, inspect {folder / (label + '.log')}")


PANEL = "g1000_eur_hm3_chr21to22"
EXT = ("bed", "bim", "fam")


def compare(actual, expected):
    a = [line.split() for line in actual.read_text(encoding="utf8").splitlines() if line.strip()]
    b = [line.split() for line in expected.read_text(encoding="utf8").splitlines() if line.strip()]
    check(a[0] == b[0] and len(a) == len(b) > 1, "LD table schema or length differs")
    fields = [3, 4, 6, 7] + ([8] if len(a[0]) == 9 else [])
    errors = {a[0][j]: 0 for j in fields}
    for left, right in zip(a[1:], b[1:]):
        check(len(left) == len(right) == len(a[0]) and left[:3] == right[:3]
              and left[5] == right[5], f"Identity, position or neighbor count differs at {left[0]}")
        for j in fields:
            x, y = float(left[j]), float(right[j])
            check(math.isfinite(x) and math.isfinite(y), f"Non-finite {left[0]} {a[0][j]}")
            delta = abs(x-y)
            errors[a[0][j]] = max(errors[a[0][j]], delta)
            check(delta <= 1e-5*max(1, abs(y)), f"{left[0]} {a[0][j]}: {x} versus {y}")
    return dict(rows=len(a)-1, max_absolute_errors=errors,
                negative_means=sum(float(r[4]) < 0 for r in a[1:]),
                reference_sha256=hashlib.sha256(expected.read_bytes()).hexdigest(),
                native_sha256=hashlib.sha256(actual.read_bytes()).hexdigest())


def score(folder, cli, prefix, regional=False, adjusted=True, cutoff=0, window=1000):
    request = dict(schema_version=1, mode="RUN", profile="GCTA-1.94.1", engine="native",
                   model="LD_SCORE_REGION" if regional else "LD_SCORE",
                   ld_window_kb=window, ld_adjusted=adjusted, ld_rsq_cutoff=cutoff,
                   maximum_native_cells=20_000_000, maximum_work=40_000_000_000,
                   preparation_note="Software control for LD scores. See comparison manifest.",
                   genotypes={ext: str(prefix.with_suffix("."+ext)) for ext in EXT}, out="fit")
    (folder / "request.json").write_text(json.dumps(request), encoding="utf8")
    run(folder, "native", *cli, "--request", "request.json")
    run(folder, "verify", *cli, "--verify", "fit")
    return folder / "fit/worker/result.score.ld"


def archive(root, out, cli):
    results = {}
    with zipfile.ZipFile(pinned(root / CAPTURES, CAPTURES)) as z:
        for platform in ("linux21", "windows21"):
            for regional in (False, True):
                for adjusted in (False, True):
                    key = f"{platform}/ld-{regional}-{adjusted}"
                    base = "current/normal-workflow-runs-1/" + key + "/"
                    folder = out / key
                    saved = folder / "saved"
                    for name in z.namelist():
                        if name.startswith(base) and not name.endswith("/"):
                            target = (saved / name[len(base):]).resolve()
                            check(target.is_relative_to(saved), "Bad capture path")
                            target.parent.mkdir(parents=True, exist_ok=True)
                            with target.open("xb") as f:
                                f.write(z.read(name))
                    run(folder, "historical", *cli, "--verify", "saved")
                    actual = score(folder, cli, saved / "inputs/genotypes", regional, adjusted)
                    result = compare(actual, saved / "worker/result.score.ld")
                    check(result["rows"] == 768, "Saved panel size")
                    check(result["negative_means"] == (423 if adjusted else 0), "Signed means")
                    results[key] = result
                    print(key, result["rows"], flush=True)
    return results


def edge_panel(prefix):
    # 13 samples. Includes missing calls, fixed and entirely missing markers,
    # an A1 frequency over 0.5, equal positions and a gap over 1 Mb.
    rows = []
    bim = []
    for i in range(40):
        genotypes = [(k*(i+1)+k*k+i//3) % 5 for k in range(13)]
        codes = [(0, 0, 2, 3, 2)[g] for g in genotypes]
        if i == 3:
            codes = [0]*13
        elif i == 6:
            codes = [1]*13
        elif i % 4 == 0:
            codes[i % 13] = 1
        data = sum(c << (2*k) for k, c in enumerate(codes))
        rows.append(data.to_bytes(4, "little"))
        bp = (i if i != 5 else 4)*3000 + (1_100_000 if i >= 22 else 0) + 1
        bim.append(f"1 rs{i} 0 {bp} A G\n")
    prefix.with_suffix(".bed").write_bytes(b"\x6c\x1b\x01"+b"".join(rows))
    prefix.with_suffix(".bim").write_text("".join(bim), encoding="ascii")
    prefix.with_suffix(".fam").write_text("".join(f"F{k} I{k} 0 0 1 -9\n" for k in range(13)),
                                          encoding="ascii")


def original(out, cli, gcta, name, prefix, regional, adjusted, cutoff, window):
    folder = out / name
    folder.mkdir()
    args = [gcta, "--bfile", prefix, "--autosome-num", "22", "--ld-wind", str(window),
            "--ld-rsq-cutoff", str(cutoff), "--thread-num", "1", "--out", "control"]
    args.extend(["--ld-score-region", "200"] if regional else ["--ld-score"])
    if adjusted:
        args.append("--ld-score-adj")
    run(folder, "upstream", *args)
    actual = score(folder, cli, prefix, regional, adjusted, cutoff, window)
    result = compare(actual, folder / "control.score.ld")
    result["settings"] = dict(regional=regional, adjusted=adjusted, cutoff=cutoff, window_kb=window)
    result["metrics"] = json.loads((folder / "fit/worker/ld-metrics.json").read_bytes())
    print(name, result["rows"], flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "out", "gcta", "panel"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[3]
    out = args.out.resolve()
    gcta = pinned(args.gcta.resolve(), "gcta")
    pinned(gcta.with_name("libomp.dll"), "libomp.dll")
    prefix = args.panel.resolve()
    manifest = root / "docs/literature/gsa-mixer/ORIGINAL-REFERENCES.json"
    pins = {Path(r["path"]).name: r["sha256"] for r in json.loads(manifest.read_bytes())["files"]}
    for ext in EXT:
        path = prefix.with_suffix("."+ext)
        check(hashlib.sha256(path.read_bytes()).hexdigest() == pins[PANEL+"."+ext], "Wrong panel")
    cli = [args.java, "-jar", args.jar.resolve(), "gcta-tools"]
    out.mkdir(parents=True)
    edge = out / "edge"
    edge_panel(edge)
    report = {}
    for regional in (False, True):
        for cutoff in (0, 0.17):
            key = f"edge-{regional}-{cutoff}"
            case = original(out, cli, gcta, key, edge, regional, True, cutoff, 15.5)
            check(case["rows"] == 40 and case["metrics"]["zero_norm_markers"] >= 2, "Edge panel")
            report[key] = case
    report.update(archive(root, out, cli))
    benchmark = original(out, cli, gcta, "eur21-22", prefix, False, True, 0, 1000)
    check(benchmark["rows"] == 34958 and benchmark["metrics"]["visited_pairs"] == 14409105,
          "Unexpected 1000 Genomes comparison")
    # This real panel exposes a six-significant-digit overshoot in the original export.
    folder = out / "eur21-22"
    request = json.loads((folder / "request.json").read_bytes())
    request.update(engine="original", runtime=str(gcta), out="adapter")
    (folder / "adapter.json").write_text(json.dumps(request), encoding="utf8")
    run(folder, "adapter-run", *cli, "--request", "adapter.json")
    run(folder, "adapter-verify", *cli, "--verify", "adapter")
    source = (folder / "adapter/worker/result.score.ld").read_bytes()
    check(source == (folder / "control.score.ld").read_bytes(), "Original LD file changed")
    model = json.loads((folder / "adapter/model-objects.json").read_bytes())
    warnings = (folder / "adapter/WARNINGS.md").read_text(encoding="utf8")
    check(model["original_max_rsq_above_one"] == 40 and "1.00001" in warnings, "Precision warning")
    benchmark["original_adapter"] = dict(preserved_bytes=True, warned_rows=40, verified=True)
    report["eur21-22"] = benchmark
    data = (json.dumps(report, indent=2, sort_keys=True, allow_nan=False)+"\n").encode()
    (out / "comparison.json").write_bytes(data)
    print("SHA256", hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
