#!/usr/bin/env python3
"""Recheck R040 Tables S14 and S33 against a local, checksum-pinned workbook."""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
import zipfile
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET

import mpmath as mp

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("jar", type=Path)
parser.add_argument("rscript", type=Path)
parser.add_argument("workbook", type=Path)
parser.add_argument("work", type=Path)
args = parser.parse_args()
args.work.mkdir()
mp.mp.dps = 100


def check(ok, label):
    if not ok:
        raise ValueError(label)


def rows(archive, index):
    prefix = "xl/"
    strings = ["".join(node.itertext()) for node in
               ET.fromstring(archive.read(prefix + "sharedStrings.xml"))]
    tree = ET.fromstring(archive.read(prefix + f"worksheets/sheet{index}.xml"))
    for row in tree.findall(".//{*}row"):
        cells = {}
        for cell in row.findall("{*}c"):
            raw = cell.findtext("{*}v")
            if raw:
                name = re.match("[A-Z]+", cell.get("r"))[0]
                cells[name] = (strings[int(raw)] if cell.get("t") == "s" else raw).strip()
        yield int(row.get("r")), cells


def combined(values):
    # Independent complex-angle form of the Cauchy upper tail.
    statistic = mp.fsum(mp.cot(mp.pi * v) for v in values) / len(values)
    return mp.atan2(1, statistic) / mp.pi


def bounds(text):
    value = Decimal(text)
    unit = Decimal(1).scaleb(value.as_tuple().exponent)
    return tuple(mp.mpf(str(value + direction * unit / 2)) for direction in (-1, 1))


def submit(name, data, combine, bits, expected=0, runtime=None):
    source = args.work / (name + ".tsv")
    destination = args.work / name
    with source.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["group", "test", "kind", "value", "aux"])
        writer.writerows(data)
    command = ["java", "-jar", str(args.jar), "rmpfr", "recover",
               "--rscript", str(runtime or args.rscript), "--input", str(source),
               "--out", str(destination), "--bits", str(bits), "--combine", combine]
    attempt = subprocess.run(command, check=False)
    status = json.loads((destination / "analysis-status.json").read_text(encoding="utf-8"))
    check(attempt.returncode == status["exit_code"] == expected, (name, status))
    if expected:
        check(not (destination / "results.tsv").exists()
              and not (destination / "combined.tsv").exists(), name)
        check(("SKIP3" if expected == 3 else "FAIL2") in
              (destination / "WARNINGS.md").read_text(encoding="utf-8"), name)
    return destination


def table(destination, filename):
    with (destination / filename).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


payload = args.workbook.read_bytes()
digest = hashlib.sha256(payload).hexdigest()
check(digest == "6579f2cc213a01e08d9bba442b79b01a88ce6df42d3e2e424b5ac2e3847d376c", digest)
with zipfile.ZipFile(io.BytesIO(payload)) as archive:
    s14 = [(f"S14_{index}", row["C"], [row[c] for c in "DEFGHIJKLM"])
           for index, row in rows(archive, 15) if index >= 5 and "B" in row]
    s33 = []
    single = "Q R S,X Y Z,AE AF AG,AL AM AN,AS AT AU,AZ BA BB,BG BH BI,BN BO BP,BU BV BW,CB CC CD,CI CJ CK,CP CQ CR"
    for index, row in rows(archive, 34):
        if index <= 5 or "B" not in row or "H" not in row:
            continue
        for cols in single.split(","):
            p, beta, se = cols.split()
            if row.get(p) == "0.00e+00":
                s33.append((f"S33_{index}", p, "wald", row[beta], row[se]))

check(len(s14) == 42 and len(s33) == 2, "Workbook selection changed")
main = s33 + [
    ("controls", "z", "z", "-60", "."),
    ("controls", "tiny", "p", "1e-9000", "."),
    ("controls", "zero", "z", "0", "."),
    ("controls", "zerochisq", "chisq", "0", "3"),
    ("controls", "even", "chisq", "1700", "4"),
    ("controls", "odd", "chisq", "1700", "7"),
    ("controls", "one", "chisq", "3600", "1"),
    ("controls", "near", "chisq", "2.4", "6"),
]
recovered = submit("tails", main, "none", 10000)
tails = table(recovered, "results.tsv")
check(len(tails) == len(main), "Tail count")
errors = []
published_zero = []
for (group, test, kind, value, aux), row in zip(main, tails):
    check((group, test) == (row["group"], row["test"]), "Tail identifiers")
    x = mp.mpf(value)
    if kind == "chisq":
        p = mp.gammainc(mp.mpf(aux)/2, x/2, mp.inf, regularized=True)
    elif kind == "p":
        p = x
    else:
        p = mp.erfc(abs(x / (mp.mpf(aux) if kind == "wald" else 1)) / mp.sqrt(2))
    errors.append(abs(mp.mpf(row["p"]) / p - 1))
    errors.append(abs(mp.mpf(row["neg_log10_p"]) + mp.log10(p)) / max(1, -mp.log10(p)))
    if kind == "wald":
        low_b, high_b = sorted(map(abs, bounds(value)))
        low_s, high_s = bounds(aux)
        published_zero.append(dict(row=group, column=test, p=mp.nstr(p, 10),
                                   rounded_input_p_range=[mp.nstr(mp.erfc(high_b / low_s / mp.sqrt(2)), 6),
                                                          mp.nstr(mp.erfc(low_b/high_s/mp.sqrt(2)), 6)]))

data = [(g, c, "p", p, ".") for g, _, values in s14 for c, p in zip("DEFGHIJKLM", values)]
extras = [("small", None, ["1e-9000", "2e-9000"]), ("ordinary", None, [".25", ".5", ".80"]),
          ("negative", None, [".9", ".95"]), ("symmetric", None, [".25", ".75"])]
for group, _, values in extras:
    data.extend((group, str(i), "p", p, ".") for i, p in enumerate(values))
analysis = submit("groups", data, "cauchy", 256)
grouped = table(analysis, "combined.tsv")
check(len(grouped) == len(s14) + len(extras), "Group count")
match = overlap = 0
deviation = []
disjoint = []
for (group, target, values), row in zip(s14 + extras, grouped):
    check(row["group"] == group and int(row["tests"]) == len(values), "Cauchy grouping")
    p = combined(list(map(mp.mpf, values)))
    errors.append(abs(mp.mpf(row["p"]) / p - 1))
    if target:
        lo, hi = bounds(target)
        val_lo, val_hi = zip(*(bounds(v) for v in values))
        close = combined(val_lo) <= hi and combined(val_hi) >= lo
        if not close:
            disjoint.append(dict(group=group, displayed=target, recomputed=mp.nstr(p, 11),
                                 lower=mp.nstr(combined(val_lo), 11), upper=mp.nstr(combined(val_hi), 11)))
        overlap += int(close)
        match += int(lo <= p <= hi)
        deviation.append(abs(p / mp.mpf(target) - 1))

check(max(errors) < mp.mpf("1e-56"), "Numerical precision")
submit("rounded-zero", [("g", "a", "p", "0", ".")], "none", 256, 2)
submit("missing", main, "none", 256, 3, args.work / "missing-Rscript")
submit("out-of-range", [("g", "a", "z", "50000", ".")], "none", 128, 2)
subprocess.run([str(args.rscript), "--vanilla", str(Path(__file__).with_name("direct.R")),
                str(args.work)], check=True)
result = dict(original_Rmpfr_direct_512_bits=10, workbook_sha256=digest, mpmath=mp.__version__,
              versions=(recovered / "runtime" / "versions.txt").read_text(encoding="utf-8").splitlines(),
              tested_tails_10000_bits=len(tails), approximate_S33=published_zero,
              tested_groups_256_bits=len(grouped), S14_comparisons=len(s14),
              S14_within_displayed_rounding=match, S14_rounding_intervals_overlap=overlap,
              S14_disjoint=disjoint, S14_max_relative_difference=mp.nstr(max(deviation), 9),
              max_normalized_error_against_mpmath=mp.nstr(max(errors), 8),
              rejected_zero=2, skipped_runtime=3, rejected_out_of_range=2)
(args.work / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result))
