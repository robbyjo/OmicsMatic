"""Blindly pool pairs of observed reference/alternate profiles from two separately sequenced iPSC preparations."""
import argparse
from collections import defaultdict
import csv
import hashlib
from pathlib import Path


def digest(name):
    return hashlib.sha256(name.encode()).digest()


def read_matrix(path):
    with path.open() as f:
        if not f.readline().startswith("%%MatrixMarket matrix coordinate "):
            raise ValueError("Expected sparse Matrix Market")
        rows = (line for line in f if line.strip() and not line.startswith("%"))
        dims = tuple(map(int, next(rows).split()))
        records = [tuple(map(int, line.split())) for line in rows]
        if len(records) != dims[2]:
            raise ValueError("Coordinate count mismatch")
        return dims, records


def mixed(counts, known, out, npairs):
    names = (counts / "barcodes.tsv").read_text().splitlines()
    with known.open() as f:
        origin = {row["barcode"]: row["source_line"] for row in csv.DictReader(f, delimiter="\t")}
    if set(origin) != set(names) or len(set(names)) != len(names):
        raise ValueError("Barcode axes differ")
    donors = sorted(set(origin.values()))
    if len(donors) != 2:
        raise ValueError("Two distinct preparations required")
    by_donor = [sorted((b for b in names if origin[b] == d), key=lambda b: digest("pair\t"+b)) for d in donors]
    if min(map(len, by_donor)) <= npairs:
        raise ValueError("Too few cells for the prespecified independent pairs")
    targets = {b: b for b in names}
    truth = dict(origin)
    for a, b in zip(by_donor[0][:npairs], by_donor[1][:npairs]):
        label = "pool-" + digest(a+"\t"+b).hex()[:16]
        if label in truth:
            raise ValueError("Mixed identifier collision")
        del truth[a], truth[b]
        truth[label] = "mixed"
        targets[a] = targets[b] = label
    out.mkdir()
    new_names = sorted(truth)
    ids = {label:i+1 for i,label in enumerate(new_names)}
    (out/"barcodes.tsv").write_text("".join(b+"\n" for b in new_names))
    with (out/"source-truth.tsv").open("x", newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["barcode","source_line"])
        w.writerows((b,truth[b]) for b in new_names)
    shape, ref = read_matrix(counts/"ref.mtx")
    other, alt = read_matrix(counts/"alt.mtx")
    if shape != other or shape[1] != len(names):
        raise ValueError("Unpaired matrix shapes")
    accum = defaultdict(lambda: [0,0])
    for (r,c,v), (rr,cc,h) in zip(ref,alt):
        if (r,c) != (rr,cc) or not 0 < r <= shape[0] or not 0 < c <= shape[1] or min(v,h) < 0:
            raise ValueError("Unpaired or invalid allele counts")
        key = (r, ids[targets[names[c-1]]])
        accum[key][0] += v
        accum[key][1] += h
    for allele, filename in enumerate(["ref.mtx", "alt.mtx"]):
        with (out/filename).open("x") as f:
            f.write(f"%%MatrixMarket matrix coordinate integer general\n% observed column sums\n{shape[0]} {len(new_names)} {len(accum)}\n")
            for (r,c), v in sorted(accum.items()):
                f.write(f"{r} {c} {v[allele]}\n")
    for records, allele in [(ref,0), (alt,1)]:
        if sum(v for _,_,v in records) != sum(x[allele] for x in accum.values()):
            raise ValueError("Allele total changed")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("counts",type=Path)
    p.add_argument("known_source",type=Path)
    p.add_argument("new_output",type=Path)
    p.add_argument("--pairs",type=int,default=32)
    a=p.parse_args()
    mixed(a.counts,a.known_source,a.new_output,a.pairs)
