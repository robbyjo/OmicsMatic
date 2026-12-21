# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare complete R049 TSV coordinate exports to drawing arguments from qqman."""
import argparse
import array
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import sys


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def doubles(path):
    with path.open("rb") as src:
        while chunk := src.read(65536):
            values = array.array("d")
            values.frombytes(chunk)
            if sys.byteorder != "little":
                values.byteswap()
            yield from values


def compare(rows, header, oracle, xname, yname, count):
    dx = dy = 0.
    n = 0
    with rows.open(encoding="utf8", newline="") as src:
        table = csv.reader(src, delimiter="\t")
        check(next(table, []) == header, f"Check the header in {rows}")
        pairs = zip(table, doubles(oracle / xname), doubles(oracle / yname), strict=True)
        for n, (row, rx, ry) in enumerate(pairs, 1):
            if len(row) != len(header):
                raise ValueError(f"Check columns at {rows.name} row {n}")
            x, y = map(float, row[-2:])
            a, b = abs(x-rx), abs(y-ry)
            if not (a <= (0 if xname == "x.bin" else 1e-12) and b <= 1e-12):
                raise ValueError(f"Unexpected coordinates at {rows.name} row {n}")
            if xname != "x.bin" and int(row[0]) != n:
                raise ValueError(f"Unexpected QQ rank {row[0]}")
            dx, dy = max(dx, a), max(dy, b)
    check(n == count, f"Expected {count} points in {rows}")
    return dict(rows=n, max_abs_x=dx, max_abs_y=dy)


def verify(study, oracle, plots):
    audit = json.loads((study / "study.json").read_text(encoding="utf8"))
    check(audit["status"] == "PASS", "Review all paper discrepancies in study.json")
    counts = audit["counts"]
    ref = {r["key"]: r["value"] for r in read(oracle / "metadata.tsv")}
    java = {r["key"]: r["value"] for r in read(plots / "summary.tsv")}
    check(ref["qqman"] == "0.1.9" and ref["mode"] == "r049", "Use the pinned R049 oracle")
    check(float(ref["diagonal_intercept"]) == 0 and float(ref["diagonal_slope"]) == 1, "Check QQ diagonal")
    for key in ("manhattan_points", "qq_points", "suggestiveline", "genomewideline",
                *[p+"_"+s for p in ("manhattan", "qq") for s in ("xmin", "xmax", "ymin", "ymax")]):
        check(math.isclose(float(ref[key]), float(java[key]), abs_tol=1e-12, rel_tol=0), f"Check {key}")
    check(float(java["suggestiveline"]) == 6 and int(java["p_below_suggestive"]) == counts["suggestive"]
          and int(java["p_below_genome_wide"]) == counts["genome_wide"], "Check the discovery thresholds")
    ticks, rt, groups = read(plots/"ticks.tsv"), read(oracle/"ticks.tsv"), read(oracle/"groups.tsv")
    check(len(ticks) == len(rt) == len(groups) == 23, "Check chromosome coverage")
    for i, (j, r, g) in enumerate(zip(ticks, rt, groups, strict=True), 1):
        check(int(j["CHR"]) == int(r["label"]) == int(g["index"]) == i and j["COUNT"] == g["count"]
              and float(j["POSITION"]) == float(r["at"]), f"Check chromosome {i}")
        check(g["color"] == ("gray10" if i % 2 else "gray60"), f"Check group color {i}")
    for name, dims in [("manhattan.png", (2400, 1240)), ("qq.png", (1400, 1400))]:
        with (plots/name).open("rb") as src:
            prefix = src.read(24)
            check(prefix.startswith(b"\x89PNG\r\n\x1a\n") and struct.unpack(">II", prefix[16:]) == dims,
                  f"Check PNG dimensions in {name}")
    man = compare(plots/"manhattan.tsv", "CHR BP SNP P POSITION LOGP".split(), oracle,
                  "x.bin", "y.bin", counts["rows"])
    qq = compare(plots/"qq.tsv", "RANK P EXPECTED OBSERVED".split(), oracle,
                 "expected.bin", "observed.bin", counts["rows"]-counts["p_equal_one"])
    return dict(status="PASS", manhattan=man, qq=qq, chromosomes=len(ticks), metadata=ref,
                study=sha(study/"study.json"), labels=sha(study/"labels.tsv"),
                tables={k: sha(plots/k) for k in ("summary.tsv", "ticks.tsv", "manhattan.png", "qq.png",
                                                 "manhattan.tsv", "qq.tsv")})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("study", "oracle", "plots", "out"):
        ap.add_argument("--"+name, type=Path, required=True)
    args = ap.parse_args()
    try:
        report = verify(args.study, args.oracle, args.plots)
        with args.out.open("x", encoding="utf8") as f:
            json.dump(report, f, indent=2, allow_nan=False)
            f.write("\n")
        print(report["manhattan"], report["qq"])
    except (ValueError, KeyError, OSError, csv.Error, struct.error) as ex:
        ap.exit(2, f"FAIL2. {ex}\nCheck the study inputs, qqman version and complete --coordinates true exports.\n")
