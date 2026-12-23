# SPDX-License-Identifier: GPL-3.0-or-later
"""Check protein-groups p230 against the original workbook and base R."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

try:
    import openpyxl
except ImportError:
    print("SKIP3. Install openpyxl to read the P230 workbook.", file=sys.stderr)
    sys.exit(3)

WORKBOOK = "cde68e462fdc9e2ee81917f55320f1c15d2c6411df3501d28ead1bfae1f38d65"
GROUPS = ("WT", "A110T", "L266S", "G267S", "R359C")
SAMPLES = tuple(f"{g}_{i}" for g in GROUPS for i in (1, 2, 3))


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def extract(path, work):
    check(hashlib.sha256(path.read_bytes()).hexdigest() == WORKBOOK, "Restore the original P230 mmc2.xlsx")
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        caption, header, *rows = book["Table S3"].values
    finally:
        book.close()
    check(caption[0].startswith("Table S4.") and header[0] == "Protein IDs" and header[4:] == SAMPLES,
          "Unexpected P230 caption or sample order")
    check(len(rows) == len({r[0] for r in rows}) == 472, "Unexpected protein groups")
    with (work / "input.tsv").open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["protein_id", *SAMPLES])
        writer.writerows([row[0], *row[4:]] for row in rows)


def run(command):
    p = subprocess.run(command, capture_output=True, timeout=180)
    if p.returncode == 3:
        raise FileNotFoundError(p.stderr[-600:].decode(errors="replace"))
    check(p.returncode == 0, (p.returncode, p.stderr[-600:]))


def read(path):
    check(path.is_file(), f"Missing output {path.name}")
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def verify(work, name, size, numeric):
    reference = read(work / "reference" / (name + ".tsv"))
    actual = read(work / "java" / (name + ".tsv"))
    check(len(reference) == len(actual) == size + 1, f"{name} row count")
    header = reference[0]
    check(header == actual[0], f"{name} column names or order")
    maximum = 0.0
    for i, (expected, got) in enumerate(zip(reference[1:], actual[1:]), 1):
        check(len(expected) == len(got) == len(header), f"{name} row {i} width")
        for column, left, right in zip(header, expected, got):
            if column in numeric:
                x, y = float(left), float(right)
                ok = math.isfinite(x) and math.isfinite(y) and math.isclose(x, y, abs_tol=1e-11, rel_tol=1e-12)
                maximum = max(maximum, abs(x - y))
            else:
                ok = left == right
            check(ok, (name, i, column, left, right))
    return maximum


def main(a):
    a.work.mkdir()
    (a.work / "reference").mkdir()
    extract(a.input, a.work)
    run([a.rscript, "--vanilla", Path(__file__).with_name("reference.R"), a.work])
    run([a.java, "-jar", a.jar, "protein-groups", "p230", "--input", a.input,
         "--out", a.work / "java", "--no-log", "--no-config"])
    status = a.work / "java/analysis-status.json"
    check(status.is_file() and json.loads(status.read_text(encoding="utf8"))["exit_code"] == 0,
          "Java analysis did not finish")
    models = ("filled_pooled", "filled_welch", "observed_pooled", "observed_welch")
    fields = {m + "_" + k for m in models for k in ("difference", "se", "df", "t", "p")}
    errors = dict(matrix=verify(a.work, "matrix", 168, set(SAMPLES)),
                  excluded=verify(a.work, "excluded", 304, set()),
                  imputed=verify(a.work, "imputed", 95, {"log2_value"}),
                  quantiles=verify(a.work, "quantiles", 15, {"q01"}),
                  contrasts=verify(a.work, "contrasts", 672, fields))
    header, *rows = read(a.work / "java/contrasts.tsv")
    flags = {k: sum(r[i] == "true" for r in rows) for i, k in enumerate(header)
             if k.endswith(("_pass", "_changed"))}
    return dict(input=472, retained=168, excluded=304, imputed=95, matrix_cells=2520,
                contrasts=len(rows), max_abs_error=errors, **flags)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "input", "rscript", "work"):
        parser.add_argument("--" + name, required=True, type=Path)
    try:
        print(json.dumps(main(parser.parse_args()), sort_keys=True, allow_nan=False))
    except FileNotFoundError as error:
        print("SKIP3. Restore the required programs and source workbook.", error, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        print("FAIL2. Check the reference versions, results and work directory.", error, file=sys.stderr)
        sys.exit(2)
