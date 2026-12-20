#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java LD with live PLINK 1.9 and independent integer moments.

The constructed genotypes exercise the filtering rules relevant to P212 and
P092. They contain no study participants or study effect estimates.
"""
import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import struct
import subprocess
import tempfile

IDS = "index half fourfifths reverse partial constant nocalls common major".split()
BP = [1, 500001, 500002, 500003, 500004, 500005, 500006, 1, 100]
CHR = [1]*7 + [2]*2
CALLS = ["000222", "000011", "000112", "222000", ".00011", "222222", "......", "000222", "222110"]
SIZE = len(IDS)
PAIRS = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (7, 8)]
LEADS = [0, 3, 7, 8]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            h.update(part)
    return h.hexdigest()


def fixture(root):
    prefix = root / "example"
    fam = [f"F s{i} 0 0 {1+i%2} -9\n" for i in range(6)] + ["F child s0 s1 1 -9\n"]
    prefix.with_suffix(".fam").write_text("".join(fam), encoding="ascii")
    bim = [f"{CHR[i]} {name} 0 {BP[i]} A G\n" for i, name in enumerate(IDS)]
    prefix.with_suffix(".bim").write_text("".join(bim), encoding="ascii")
    bed = bytearray([0x6c, 0x1b, 0x01])
    code = {"2": 0, ".": 1, "1": 2, "0": 3}
    for calls in CALLS:
        # A seventh call tests founder exclusion. Leave the last padding bits zero.
        bits = sum(code[x] << (2*k) for k, x in enumerate(calls+"1"))
        bed.extend(struct.pack("<H", bits))
    prefix.with_suffix(".bed").write_bytes(bed)
    (root/"leads.txt").write_text("".join(IDS[i]+"\n" for i in LEADS), encoding="ascii")
    (root/"pairs.tsv").write_text("SNP_A\tSNP_B\n" + "".join(
        f"{IDS[i]}\t{IDS[j]}\n" for i, j in PAIRS), encoding="ascii")
    return prefix


def oracle(i, j, minor=False):
    def calls(k):
        row = [None if x == "." else int(x) for x in CALLS[k]]
        observed = [x for x in row if x is not None]
        if minor and sum(observed) > len(observed):
            return [None if x is None else 2-x for x in row]
        return row

    xy = [(x, y) for x, y in zip(calls(i), calls(j)) if x is not None and y is not None]
    n = len(xy)
    sx = sum(x for x, y in xy)
    sy = sum(y for x, y in xy)
    xy_num = n*sum(x*y for x, y in xy) - sx*sy
    denom = (n*sum(x*x for x, y in xy) - sx*sx)*(n*sum(y*y for x, y in xy) - sy*sy)
    if not denom:
        return n, math.nan, None
    return n, xy_num/math.sqrt(denom), Fraction(xy_num**2, denom)


def run(cmd, root):
    p = subprocess.run(cmd, cwd=root, capture_output=True, timeout=120)
    if p.returncode:
        msg = (p.stdout+p.stderr).decode("utf-8", errors="replace")
        raise RuntimeError(f"{cmd[0]} exit {p.returncode}\n{msg[-2000:]}")


def compare(x, y, label, tolerance=2e-14):
    if math.isnan(x) and math.isnan(y):
        return 0.0
    require(math.isfinite(x) and math.isfinite(y) and abs(x-y) <= tolerance,
            f"{label} expected {x}, observed {y}")
    return abs(x-y)


def matrix(java, plink, order, root):
    output = root / order
    capture = root / ("original-" + order)
    opts = ["--keep-allele-order"] if order == "bim" else []
    run([*plink, *opts, "--r", "square", "bin", "--out", capture], root)
    run([*java, "--stat", "r", "--format", "square", "--encoding", "bin",
         "--allele-order", order, "--out", output], root)
    fmt = f"<{SIZE*SIZE}d"
    original = struct.unpack(fmt, capture.with_suffix(".ld.bin").read_bytes())
    native = struct.unpack(fmt, (output/"plink.ld.bin").read_bytes())
    counts = [[int(v) for v in line.split("\t")]
              for line in (output/"paired-n.tsv").read_text().splitlines()]
    require(len(counts) == SIZE and all(len(row) == SIZE for row in counts), "Bad paired-n dimensions")
    maximum = independent = undefined = negative = 0
    for k, (upstream, observed) in enumerate(zip(original, native)):
        i, j = divmod(k, SIZE)
        n, expected, _ = oracle(i, j, order == "minor")
        label = f"{order} {IDS[i]}/{IDS[j]}"
        require(counts[i][j] == n, f"{label} expected {n} complete founders")
        maximum = max(maximum, compare(upstream, observed, label))
        independent = max(independent, compare(expected, observed, label))
        undefined += int(math.isnan(expected))
        negative += int(expected < 0)
    return dict(cells=len(native), undefined_cells=undefined, negative_cells=negative,
                paired_n_cells=SIZE*SIZE, max_abs_error=maximum, max_abs_oracle_error=independent,
                common_major_r=native[7*SIZE+8])


def table(path, stat, original=False):
    lines = path.read_text(encoding="ascii").splitlines()
    rows = ([s.split() for s in lines if s.strip()] if original else
            [s.split("\t") for s in lines])
    require(rows and rows[0] == ["CHR_A", "BP_A", "SNP_A", "CHR_B", "BP_B", "SNP_B", stat],
            f"{path} wrong header")
    result = {}
    for row in rows[1:]:
        require(len(row) == 7, f"{path} wrong columns")
        i, j = IDS.index(row[2]), IDS.index(row[5])
        require(row[:6] == [str(CHR[i]), str(BP[i]), IDS[i], str(CHR[j]), str(BP[j]), IDS[j]],
                f"{path} changed coordinates")
        require((i, j) not in result, f"{path} repeated pair")
        result[i, j] = float(row[6])
    return result


def leads(java, plink, root):
    opts = ["--ld-window", "10", "--ld-window-kb", "1000", "--ld-window-r2", "0",
            "--ld-snp-list", root/"leads.txt"]
    out = root/"leads"
    run([*plink, "--r", "--keep-allele-order", *opts, "--out", root/"original"], root)
    run([*java, "--stat", "r", "--format", "table", "--allele-order", "bim",
         *opts, "--out", out], root)
    ref = table(root/"original.ld", "R", True)
    native = table(out/"plink.ld", "R")
    require(list(ref) == list(native), f"Lead pair order differs {list(ref)} vs {list(native)}")
    expected = {(i, j) for i in LEADS for j in range(SIZE)
                if CHR[i] == CHR[j] and oracle(i, j)[2] is not None}
    require(set(ref) == expected, f"Lead pairs differ from oracle {set(ref) ^ expected}")
    worst = printed = 0
    for pair, value in native.items():
        # PLINK text tables print six significant digits.
        printed = max(printed, compare(ref[pair], value, str(pair), 5.1e-7))
        worst = max(worst, compare(oracle(*pair)[1], value, str(pair)))
    return dict(rows=len(ref), self_pairs=sum(i == j for i, j in ref),
                max_abs_printed_error=printed, max_abs_oracle_error=worst)


def study(java, root, paper):
    is212 = paper == "P212"
    floor, rule = ("0.5", "ge") if is212 else ("0.8", "gt")
    window = ["--ld-window-kb", "500"] if is212 else []
    out = root/paper
    run([*java, "--stat", "r2", "--format", "table", "--allele-order", "bim",
         "--pairs", root/"pairs.tsv", "--ld-window-r2", floor, "--r2-rule", rule,
         *window, "--out", out], root)
    result = table(out/"plink.ld", "R2")
    expected = {}
    for i, j in PAIRS:
        _, _, ratio = oracle(i, j)
        if is212 and abs(BP[i]-BP[j]) > 500000:
            continue
        if ratio > Fraction(floor) or (rule == "ge" and ratio == Fraction(floor)):
            expected[i, j] = float(ratio)
    require(expected and list(result) == list(expected),
            f"{paper} expected {list(expected)}, got {list(result)}")
    worst = max(compare(x, result[pair], str(pair)) for pair, x in expected.items())
    return dict(requested=len(PAIRS), rows=len(result), max_abs_error=worst,
                matches=[[IDS[i], IDS[j]] for i, j in result])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "plink", "report"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new report path")
    java, jar, plink = (p.resolve(strict=True) for p in (args.java, args.jar, args.plink))
    jh, ph = sha(jar), sha(plink)
    with tempfile.TemporaryDirectory(prefix="signed ld ") as temp:
        root = Path(temp)
        prefix = fixture(root)
        cmd = [java, "-jar", jar, "plink-tools", "--task", "ld", "--bfile", prefix,
               "--no-log", "--no-config"]
        original = [plink, "--bfile", prefix, "--memory", "128", "--threads", "1"]
        matrices = {order: matrix(cmd, original, order, root) for order in ("bim", "minor")}
        lead = leads(cmd, original, root)
        studies = {key: study(cmd, root, key) for key in ("P212", "P092")}
        version = (root/"original.log").read_text(errors="replace").splitlines()[0].strip()
    require(sha(jar) == jh and sha(plink) == ph, "Executable changed during checks")
    report = dict(status="PASS", jar_sha256=jh, plink_sha256=ph, plink_version=version,
                  fixture="synthetic", founders=6, nonfounders=1, variants=SIZE,
                  matrices=matrices, matrix_cells=2*SIZE*SIZE, paired_n_cells=2*SIZE*SIZE,
                  leads=lead, studies=studies)
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS", version, args.report)


if __name__ == "__main__":
    main()
