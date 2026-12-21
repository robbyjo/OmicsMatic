# SPDX-License-Identifier: GPL-3.0-or-later
"""Check intogen roles on four archived aggregate dNdScv controls and binary64 boundaries.

The software controls cannot establish P042 study estimates, combined significance
or the authors' manual decisions.
"""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile


ARCHIVE = (Path(__file__).resolve().parents[3] /
           "docs/literature/dndscv-workflow-development/controls.zip")
ROOT = ("build/literature-review/dndscv-runtime/runtime-validation-2/"
        "original-options-and-gene-set/result/")
ARCHIVE_PIN = (33386298, "177b5ebf6c00ed2b539cdc031f42771859ebabb3dfc2febdb90d428e67b732dd")
INDEX_PIN = (2472352, "6a031f470d3c286d04762f7a42975e1794653e955f3c9b2d0bca6281dc49a43e")
STATUS_PIN = (978, "f499226ecdcce24437d781e2bc57592cd88bfd9daef0e6e65c627b681bb25837")
CONTROLS = {
    "default-event-limits": (18333, "4582e16b03600a3aa3f23fb126c583c3493dd21e6bb9e640c07b1fe85f497d2d"),
    "targeted-12": (19692, "9c4b24ad5436b4a2245a3f58d566e9b5c6b2b2bc12c7f9530531512b1f6e5528"),
    "targeted-192": (19627, "45fd5cec6b9dc774f0470ac58afd2a6f91c22faba09d8cbb259914fa1e2875d9"),
    "unconstrained-truncation": (19196, "40650d0a37e526fb2570adae56f801ef1eaf8a1d02167a8dd8ec7cbf5e19adff"),
}
SOURCE = ("gene_name", "n_mis", "n_non", "wmis_cv", "wnon_cv")
RESULT = ("SYMBOL", "wmis_cv", "wnon_cv", "distance", "paper_role", "intogen_role",
          "direction_conflict", "q_status", "disposition")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def controls():
    require((ARCHIVE.stat().st_size, sha(ARCHIVE)) == ARCHIVE_PIN, "Restore the pinned controls.zip")
    with ZipFile(ARCHIVE) as z:
        def read(name, pin):
            data = z.read(name)
            require((len(data), hashlib.sha256(data).hexdigest()) == pin, f"Bad control object {name}")
            return data

        index = json.loads(read("logical-files.json", INDEX_PIN))["files"]

        def member(relative, pin):
            record = index[ROOT+relative]
            require((record["bytes"], record["sha256"]) == pin, f"Unexpected control {relative}")
            return read("objects/"+pin[1], pin)

        status = json.loads(member("analysis-status.json", STATUS_PIN))
        require(status["result_admitted"] is True and status["analyses"] == len(CONTROLS)
                and status["status"] == "PASS_ORIGINAL_DNDSCV_SELECTION_WORKFLOW",
                "Original aggregate controls were not admitted")
        return {name: member(f"results/{name}/sel_cv.tsv", pin) for name, pin in CONTROLS.items()}


def table(data, required):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t")
    names = reader.fieldnames
    require(names and len(set(names)) == len(names) and set(required) <= set(names),
            f"Check columns {required}")
    rows = list(reader)
    require(rows and all(None not in row and None not in row.values() for row in rows), "Ragged table")
    return rows


def tier_role(mis, non, n_mis, n_non):
    # IntOGen v2023 caps large estimates with no supporting events before its ambiguity test.
    left = min(mis, 1) if n_mis == 0 else mis
    right = min(non, 1) if n_non == 0 else non
    if max(left, right) <= 1 or abs(left-right)/math.sqrt(2) < .1:
        return "ambiguous"
    return "Act" if left > right else "LoF"


def compare(data, result, expected_count):
    source = table(data, SOURCE)
    actual = table(result, RESULT)
    require(len({r["gene_name"] for r in source}) == len(source) == len(actual) == expected_count,
            "Check aggregate symbol count and uniqueness")
    roles, tiers, conflicts, checks = Counter(), Counter(), 0, 0
    for row, out in zip(source, actual, strict=True):
        name = row["gene_name"]
        require(name and name == out["SYMBOL"], f"Gene identity or order changed at {name}")
        mis, non = float(row["wmis_cv"]), float(row["wnon_cv"])
        distance = (mis-non)/math.sqrt(2)
        for field, value in (("wmis_cv", mis), ("wnon_cv", non), ("distance", distance)):
            require(math.isfinite(value) and float(out[field]) == value, f"{name} {field} differs")
            checks += 1
        role = ("ONCOGENE" if distance > .1 else
                "TUMOUR_SUPPRESSOR" if distance < .1 else "UNSPECIFIED")
        tier = tier_role(mis, non, int(row["n_mis"]), int(row["n_non"]))
        conflict = 0 <= distance < .1
        require(out["paper_role"] == role and out["intogen_role"] == tier, f"{name} role mismatch")
        require(out["direction_conflict"] == str(conflict).lower(), f"{name} conflict mismatch")
        require(out["q_status"] == "MISSING" and out["disposition"] == "NO_Q",
                f"{name} must not use dNdScv q values as combined significance")
        roles[role] += 1
        tiers[tier] += 1
        conflicts += conflict
    return dict(rows=len(actual), numeric_checks=checks, paper_roles=dict(roles), intogen_roles=dict(tiers),
                direction_conflicts=conflicts, input_sha256=hashlib.sha256(data).hexdigest(),
                output_sha256=hashlib.sha256(result).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "work"):
        parser.add_argument("--"+name, type=lambda x: Path(x).resolve(), required=True)
    args = parser.parse_args()
    for path in (args.java, args.jar, ARCHIVE):
        if not path.is_file():
            raise FileNotFoundError(2, "Missing prerequisite", str(path))
    inputs = controls()
    args.work.mkdir(parents=True)

    def run(name, data, expected=0):
        source, dest = args.work/(name+".tsv"), args.work/name
        if data is not None:
            source.write_bytes(data)
        cmd = [args.java, "-jar", args.jar, "intogen", "roles", "--dndscv", source, "--out", dest]
        proc = subprocess.run(cmd, cwd=args.work, timeout=180, capture_output=True)
        require(proc.returncode == expected, f"{name} exit {proc.returncode}, expected {expected}. "
                f"{proc.stderr[-600:]!r} {proc.stdout[-300:]!r}")
        out = dest/"roles.tsv"
        if expected:
            tag = b"SKIP3" if expected == 3 else b"FAIL2"
            require(tag in proc.stderr and not out.exists(), f"{name} needs a warning and no role table")
            return proc.returncode
        return out.read_bytes()

    report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  archive_sha256=ARCHIVE_PIN[1], status_sha256=STATUS_PIN[1], source_prefix=ROOT,
                  scope="Archived software controls only. No P042 patient or study estimates.",
                  rows=0, numeric_checks=0, cases={})
    for name, data in inputs.items():
        stats = compare(data, run(name, data), 75)
        report["cases"][name] = stats
        report["rows"] += stats["rows"]
        report["numeric_checks"] += stats["numeric_checks"]

    # Adjacent binary64 inputs yield one distance below 0.1, an exact tie and one above.
    header = "\t".join(SOURCE)+"\n"
    boundary = (header +
                "below\t1\t0\t0.1414213562373095\t0\n"
                "tie\t1\t0\t0.14142135623730953\t0\n"
                "above\t1\t0\t0.14142135623730956\t0\n"
                "zero\t1\t1\t2\t2\n"
                "clamped\t0\t1\t4\t2\n"
                "negative\t1\t1\t1\t2\n").encode()
    result = run("boundary", boundary)
    report["boundary"] = compare(boundary, result, 6)
    require([r["paper_role"] for r in table(result, RESULT)][:3] ==
            ["TUMOUR_SUPPRESSOR", "UNSPECIFIED", "ONCOGENE"], "Check binary64 boundary semantics")
    duplicate = (header+"repeat\t1\t1\t2\t1\nrepeat\t2\t1\t3\t1\n").encode()
    report["negative"] = {"missing": run("missing", None, 3), "duplicate": run("duplicate", duplicate, 2)}
    require(sha(args.jar) == report["jar_sha256"], "The JAR changed during verification")
    (args.work/"comparison.json").write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False)+"\n",
                                             encoding="utf-8")
    print(report["rows"], "archived rows,", report["numeric_checks"], "numeric comparisons and 6 boundary rows")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} before retrying.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the controls and JAR, then retry in a fresh directory.", file=sys.stderr)
        sys.exit(2)
