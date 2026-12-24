# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic many-marker LD regression test. No study genotypes or phenotype labels."""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path
from random import Random
import subprocess

TARGETS, QUERIES, SAMPLES = 142831, 3324, 64
STEP, WINDOW = 10000, 100000
CONTIGS = 22


def test(args):
    args.out.mkdir()
    rng = Random(193)
    choices = ["0|0", "0|1", "1|0", "1|1", ".|."]
    calls = [[rng.choice(choices) for _ in range(SAMPLES)] for _ in range(32)]
    calls[0] = ["0|0"]*SAMPLES
    # One independent query every 42 targets. The query and target records
    # occupy different positions. Reverse target order and interleave contigs.
    def coords(i):
        return (i % CONTIGS + 1, (i // CONTIGS + 1)*STEP)

    anchors = [42*i for i in range(QUERIES)]
    panel = args.out/"panel.vcf"
    queries = args.out/"queries.tsv"
    targets = args.out/"targets.tsv"
    with panel.open("w", encoding="ascii") as f, queries.open("w", encoding="ascii") as q, targets.open("w", encoding="ascii") as t:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
        f.write("".join(f"\ts{i}" for i in range(SAMPLES))+"\n")
        t.write("ID\tTRAIT\n")
        q.write("ID\tEVENT\n")
        for i in range(TARGETS-1, -1, -1):
            chrom, pos = coords(i)
            f.write(f"{chrom}\t{pos}\tt{i}\tA\tC\t.\tPASS\t.\tGT\t"+"\t".join(calls[i % 32])+"\n")
            t.write(f"t{i}\ttrait{i}\n")
        for j, i in enumerate(anchors):
            chrom, pos = coords(i)
            f.write(f"{chrom}\t{pos+1}\tq{j}\tT\tG\t.\tPASS\t.\tGT\t"+"\t".join(calls[i % 32])+"\n")
            q.write(f"q{j}\tevent{j}\n")
    dest = args.out/"screen"
    subprocess.run([args.java, "-Xmx512m", "-jar", args.jar, "vcftools", "ld-screen",
                    "--input", panel, "--queries", queries, "--targets", targets, "--window-bp", str(WINDOW),
                    "--mode", "both", "--write-all", "true", "--out", dest, "--no-log", "--no-config"], check=True)

    @lru_cache(None)
    def exact(i, j, phased):
        matched = [(x, y) for x, y in zip(calls[i], calls[j], strict=True) if "." not in x+y]
        if phased:
            points = [(int(a[k]), int(b[k])) for a, b in matched for k in (0, 2)]
        else:
            points = [(a.count("1"), b.count("1")) for a, b in matched]
        n = len(points)
        sx = sum(x for x, _ in points)
        sy = sum(y for _, y in points)
        xc = [n*x-sx for x, _ in points]
        yc = [n*y-sy for _, y in points]
        den = sum(x*x for x in xc)*sum(y*y for y in yc)
        num = sum(x*y for x, y in zip(xc, yc, strict=True))**2
        return len(matched), Fraction(num, den) if den else None

    # Enumerate adjacent physical positions independently of the Java index.
    expected = {}
    tested = 0
    for j, i in enumerate(anchors):
        center = coords(i)[1]+1
        expected[j] = {i+k*CONTIGS for k in range(-11, 12) if 0 <= i+k*CONTIGS < TARGETS
                       and abs(coords(i+k*CONTIGS)[1]-center) <= WINDOW}
        tested += len(expected[j])
    with (dest/"queries.tsv").open(encoding="utf8") as f:
        data = list(csv.DictReader(f, delimiter="\t"))
        assert len(data) == QUERIES
        for j, row in enumerate(data):
            assert row["ID"] == f"q{j}" and int(row["TESTED"]) == len(expected[j])
            assert sum(int(row[k]) for k in ["TESTED", "OTHER_CHROM", "OUTSIDE_WINDOW"]) == TARGETS
    hits, unavailable, checked = set(), 0, 0
    with (dest/"pairs.tsv").open(encoding="utf8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            j, k = int(row["ID1"][1:]), int(row["ID2"][1:])
            expected[j].remove(k)
            for mode in ("GENO", "HAP"):
                complete, score = exact(anchors[j] % 32, k % 32, mode == "HAP")
                assert int(row["N_INDV"]) == complete
                val = float(row[mode+"_R2"])
                if score is None:
                    assert math.isnan(val) and row[mode+"_PASS"] == "NA"
                    unavailable += 1
                else:
                    assert math.isclose(val, float(score), abs_tol=1e-14, rel_tol=1e-14)
                    passed = score > Fraction(4, 5)
                    assert row[mode+"_PASS"] == str(passed).lower()
                    if passed:
                        hits.add((row["ID1"], row["ID2"]))
                    checked += 1
    assert not any(expected.values()) and checked+unavailable == 2*tested
    for name in ("links.tsv", "event-traits.tsv"):
        with (dest/name).open(encoding="utf8") as f:
            pairs = [(r["ID1"], r["ID2"]) for r in csv.DictReader(f, delimiter="\t")]
            assert len(pairs) == len(hits) and set(pairs) == hits
    return dict(synthetic=True, samples=SAMPLES, targets=TARGETS, queries=QUERIES, contigs=CONTIGS,
                window_bp=WINDOW, tested_pairs=tested, finite_estimates_checked=checked,
                unavailable_estimates_checked=unavailable, linked_pairs=len(hits), java_heap_cap_mib=512)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("java")
    parser.add_argument("jar", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    report = test(args)
    (args.out/"scale.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
    print(report)
