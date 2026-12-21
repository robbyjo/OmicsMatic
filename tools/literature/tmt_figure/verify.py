# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise one-to-one matching with controlled reporter tables and known t statistics."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, header, records):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writerow(header)
        writer.writerows(records)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def arguments(description, study=False):
    parser = argparse.ArgumentParser(description=description)
    for name in ("java", "jar", "work", *(["refs"] if study else [])):
        parser.add_argument("--"+name, type=lambda p: Path(p).resolve(), required=True)
    args = parser.parse_args()
    for p in (args.jar, args.java):
        if not p.is_file():
            raise FileNotFoundError(2, "Missing dependency", str(p))
    args.work.mkdir(parents=True)
    return args


def execute(args, label, groups, figure, *options, code=0):
    dest = args.work/label
    cmd = [args.java, "-jar", args.jar, "maxquant-tmt", "figure", "--groups", groups,
           "--figure", figure, *options, "--out", dest]
    result = subprocess.run(cmd, cwd=args.work, text=True, capture_output=True, timeout=240)
    require(result.returncode == code, f"Check {label} exit {result.returncode}. {result.stderr[-320:]}")
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == code, "Incorrect status")
    warnings = (dest/"WARNINGS.md").read_text(encoding="utf8")
    require("Licensed search skipped" in warnings, "Missing license warning")
    if code:
        require(("SKIP3" if code == 3 else "FAIL2") in warnings
                and not any(dest.glob("*.tsv")), "Failed operation admitted results")
    return dest


def check():
    args = arguments(__doc__)
    jar = sha(args.jar)
    header = ["id", "Protein IDs", "Gene names", "Fasta headers", "Reverse", "Potential contaminant",
              "Only identified by site", "Unique peptides", "Razor + unique peptides"]
    header += ["Reporter intensity corrected "+str(i) for i in range(1, 11)]

    def group(i, name, direction, alt=""):
        values = [16]*10
        for j, k in enumerate((3, 5, 7), 1):
            values[k-1] = 16*(2**(direction*j))
        return [i, "P"+str(i), name, alt, "", "", "", 1, 1, *values]

    # The middle row fixes all ten medians at log2(16). For either extreme, |t| = sqrt(12), df = 4.
    lp = -math.log10(1-9*math.sqrt(3)/16)
    groups, figure = args.work/"groups.tsv", args.work/"points.tsv"
    fh = ["Name", "logp1", "logFC1"]
    data = [group(4, "D", 1), group(6, "D", -1), group(8, "MID", 0)]
    table(groups, header, data)
    table(figure, fh, [["D", 0, -2], ["MID", 0, 0], ["D", 1, 2]])
    cases = {}
    for key, extra, labels in [("separate", [], ["REPEATED_NAME", "UNIQUE_NAME", "REPEATED_NAME"]),
                               ("tie", ["--effect-tolerance", "4"], ["AMBIGUOUS", "UNIQUE_NAME", "AMBIGUOUS"])]:
        dest = execute(args, key, groups, figure, *extra)
        rows = read(dest/"figure.tsv")
        require([r["match"] for r in rows] == labels, key)
        cases[key] = sha(dest/"figure.tsv")
        if key == "separate":
            require([r["group_id"] for r in rows] == ["6", "8", "4"], "Reversed effects")
            for i in (0, 2):
                require(abs(float(rows[i]["logp"])-lp) < 1e-12 and rows[i]["logp_status"] == "FAIL",
                        "Check t distribution")
            require(rows[1]["logp_status"] == "NA", "Zero standard error")
        else:
            require([r["group_id"] for r in rows] == ["", "8", ""], "Ties resolved using log P")
    # Competing names could otherwise use the same group twice. Ignore a mismatched accession.
    alternate, conflicts = args.work/"alt.tsv", args.work/"conflicts.tsv"
    table(alternate, header, [group(4, "OLD", 1, "sp|P4|X GN=NEW"),
                              group(6, "", -1, "sp|OTHER|Y GN=WRONG"), group(8, "MID", 0)])
    table(conflicts, fh, [["OLD", 0, 2], ["OLD", 0, -4], ["NEW", 0, 2],
                          ["WRONG", 1, -2], ["MID", 0, 0]])
    dest = execute(args, "reverse", alternate, conflicts)
    rows = read(dest/"figure.tsv")
    require([r["match"] for r in rows] == ["AMBIGUOUS", "UNMATCHED", "AMBIGUOUS", "UNMATCHED", "UNIQUE_NAME"],
            "Reverse conflicts or accession checks differ")
    cases["reverse"] = sha(dest/"figure.tsv")
    malformed = args.work/"invalid.tsv"
    table(malformed, fh, [["D", 1, 2], ["D", "NaN", -2]])
    negative = {"malformed": 2, "missing": 3}
    execute(args, "malformed", groups, malformed, code=2)
    execute(args, "missing", groups, args.work/"missing.tsv", code=3)
    require(sha(args.jar) == jar, "JAR changed")
    report = dict(jar_sha256=jar, verifier_sha256=sha(Path(__file__)), cases=cases, negative=negative)
    (args.work/"comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
    print("Verified independent t probabilities, competing assignments and unavailable inputs.")


def main(fn):
    try:
        fn()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} and retry.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the inputs and choose a new work directory.", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main(check)
