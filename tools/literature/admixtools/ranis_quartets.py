"""Select every supported f4 quartet from the Ranis SI 4.8 and 4.9 and prepare the released genotype columns."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import openpyxl

# The released shotgun individuals and chimpanzee match biological identities.
# The deposited manifesto/no-singleton marker and call sets differ from 1240k.
GROUPS = {"Ranis13.SG": "RNI013", "ZlatyKun.SG_new": "ZKU002",
          "Altai_snpAD": "Altai", "Chagyrskaya8_snpAD": "Chagyrskaya8",
          "Vindija33.19_snpAD": "Vindija33.19", "Denisova3_snpAD": "Denisova",
          "Chimp.REF": "Chimp"}
STEM = "all_ind.manifesto.no_sing"
WORKBOOK = "f6264a32cfe7c747f0283e8765797387c071b51bc109c4ca1e2e5398f459970d"


def prepare(release, workbook, dest):
    dest.mkdir(parents=True, exist_ok=False)
    bookhash = hashlib.sha256(workbook.read_bytes()).hexdigest()
    if bookhash != WORKBOOK:
        raise ValueError("Unexpected published Ranis workbook")
    w = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    tests = []
    for sheet in ["S4.8", "S4.9"]:
        for row_number, row in enumerate(w[sheet].values, 1):
            if len(row) < 10 or not all(label in GROUPS for label in row[:4]):
                continue
            if not all(isinstance(v, (int, float)) for v in row[4:10]):
                raise ValueError(f"Invalid numeric row {sheet} {row_number}")
            tests.append({"sheet": sheet, "row": row_number, "paper_groups": row[:4],
                          "groups": [GROUPS[x] for x in row[:4]], "f4": row[4],
                          "se": row[5], "z": row[6], "snps": int(row[9])})
    w.close()
    if len(tests) != 28 or len({tuple(r["groups"]) for r in tests}) != len(tests):
        raise ValueError("Unexpected paper quartet selection")
    individuals = [r.split() for r in (release / (STEM + ".ind")).read_text().splitlines()]
    subset = [(i, r) for i, r in enumerate(individuals) if r[2] in GROUPS.values()]
    labels = [r[2] for _, r in subset]
    if len(labels) != len(GROUPS) or set(labels) != set(GROUPS.values()):
        raise ValueError("Expected exactly one individual per named genotype")
    (dest / "study.ind").write_text("".join(" ".join(r) + "\n" for _, r in subset))
    (dest / "quartets.txt").write_text("".join(" ".join(t["groups"]) + "\n" for t in tests))
    geno = release / (STEM + ".geno")
    stride = len(individuals) + 1
    total, remain = divmod(geno.stat().st_size, stride)
    if remain or total != 7293329:
        raise ValueError("Unexpected EIGENSTRAT record width or record count")
    source = np.memmap(geno, mode="r", dtype=np.uint8, shape=(total, stride))
    indices = [i for i, _ in subset]
    calls = [tuple(labels.index(k) for k in t["groups"]) for t in tests]
    sums = np.zeros(len(tests), dtype=np.int64)
    counts = np.zeros_like(sums)
    seen = 0
    with (dest / "study.geno").open("xb") as f, (release / (STEM + ".snp")).open("rb") as snps:
        for offset in range(0, total, 16384):
            block = source[offset:offset + 16384]
            if np.any(block[:, -1] != 10):
                raise ValueError("Invalid EIGENSTRAT record boundary")
            columns = block[:, indices]
            if not np.isin(columns, [48, 49, 50, 57]).all():
                raise ValueError("Invalid genotype")
            output = np.empty((len(block), len(indices) + 1), dtype=np.uint8)
            output[:, :-1] = columns
            output[:, -1] = 10
            f.write(output.tobytes())
            chroms = [int(next(snps).split()[1]) for _ in range(len(block))]
            selected = (np.array(chroms) >= 1) & (np.array(chroms) <= 22)
            seen += sum(chroms.count(c) for c in range(1, 23))
            g = columns[selected].astype(np.int16) - 48
            for j, (a,b,c,d) in enumerate(calls):
                keep = (g[:, a] != 9) & (g[:, b] != 9) & (g[:, c] != 9) & (g[:, d] != 9)
                sums[j] += ((g[keep,a]-g[keep,b]) * (g[keep,c]-g[keep,d])).sum()
                counts[j] += keep.sum()
        if snps.readline():
            raise ValueError("Too many SNP records")
    for t, n, numer in zip(tests, counts, sums):
        t.update(oracle_snps=int(n), oracle_f4=int(numer)/(4*int(n)))
    (dest / "selection.json").write_text(json.dumps({"study":"P025","workbook_sha256":bookhash,
        "input_sites":total,"input_autosomal_sites":seen,"input_individuals":len(individuals),
        "retained_individuals":len(subset),"comparisons":tests}, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ("release", "workbook", "out"):
        p.add_argument("--"+flag, type=Path, required=True)
    args = p.parse_args()
    prepare(args.release, args.workbook, args.out)
