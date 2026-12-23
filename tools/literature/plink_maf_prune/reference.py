# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent BED count calculations and deterministic pruning controls."""
import csv
import hashlib
import math
import runpy
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
panel = runpy.run_path(str(HERE.parent / "native_pruning" / "verify.py"))["panel"]


def check(condition, label):
    if not condition:
        raise ValueError(label)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def identity(ids):
    return dict(n=len(ids), sha256=hashlib.sha256("".join(x+"\n" for x in ids).encode()).hexdigest())


def counts(prefix, keep=None, extract=None):
    fam = [s.split() for s in prefix.with_suffix(".fam").read_text().splitlines()]
    individuals = None if not keep else {tuple(s.split()) for s in keep.read_text().splitlines()}
    founders = [i for i, f in enumerate(fam) if f[2:4] == ["0", "0"]
                and (individuals is None or tuple(f[:2]) in individuals)]
    markers = set(extract.read_text().splitlines()) if extract else None
    width = (len(fam)+3)//4
    with prefix.with_suffix(".bed").open("rb") as bed:
        check(bed.read(3) == b"\x6c\x1b\x01", "BED orientation")
        out = {}
        for line in prefix.with_suffix(".bim").read_text().splitlines():
            chrom, snp, _, _, _, _ = line.split()
            packed = bed.read(width)
            check(len(packed) == width, "BED row")
            if not (1 <= int(chrom) <= 22) or (markers is not None and snp not in markers):
                continue
            hist = [0]*4
            for i in founders:
                hist[packed[i//4] >> (2*(i%4)) & 3] += 1
            n = len(founders) - hist[1]
            ref = 2*hist[3]+hist[2]
            out[snp] = (n, min(ref, 2*n-ref))
        check(not bed.read(1), "extra BED rows")
    return len(founders), out


def expected(data, threshold, strict):
    t = Decimal(threshold)
    return [s for s, (n, mac) in data.items() if
            (mac > 2*n*t if strict else mac >= 2*n*t)]


def audit(target, data, eligible):
    table = read(target / "maf.tsv")
    check([r["SNP"] for r in table] == list(data), "frequency audit order")
    check([r["SNP"] for r in table if r["decision"].startswith("PASS")] == eligible, "MAF membership")
    for row in table:
        n, mac = data[row["SNP"]]
        check(int(row["called"]) == n, "called founders")
        if not n:
            check(row["minor_count"] == row["maf"] == "NA", "unobserved calls")
        else:
            check(int(row["minor_count"]) == mac and math.isclose(float(row["maf"]), mac/(2*n),
                  abs_tol=1e-15, rel_tol=0), "minor allele frequency")


def controls(root):
    # At 100 founders one copy is exactly 0.5%. Count windows must skip every preexcluded row.
    def copies(k, n):
        return [2]*(k//2)+[1]*(k%2)+[0]*(n-(k+1)//2)

    def long_panel():
        for i in range(62025):
            v = copies([1, 2, 3, 45, 18, 99, 199, 175][i % 8] if i < 7200 else [4, 18, 63, 37][i%4], 100)
            offset = (i//11)%7
            yield (1, 11*i+1, v[offset:]+v[:offset])

    panel(root / "boundary", [(1, i+1, copies(k, 100)) for i, k in
          enumerate((1, 2, 3, 30, 60, 90, 199, 198, 197, 150))]
          + [(2, 10, [None]*100), (3, 100, [1]*100), (4, 150, [1]+[0]*49+[None]*50)], 100)
    panel(root / "large", long_panel(), 100)
    # The four extra founders would affect both numerator and denominator without --keep.
    panel(root / "subset", [(1, i*250000+1, copies(k, 50000)+[2,2,2,2,2,2])
          for i, k in enumerate((999,1000,1001,5000,8700,33000,46300,99000,99001,18500))], 50004, 2)
    (root / "subset" / "subset.keep").write_text("".join(f"F I{i}\n" for i in range(50000)))
    (root / "subset" / "selected.txt").write_text("".join(f"V{i}\n" for i in reversed(range(9))))
    panel(root / "rare", [(1, 1+i, copies(k, 1000)) for i, k in
          enumerate((1, 1999, 2, 20, 100, 1100, 1700))], 1000)
