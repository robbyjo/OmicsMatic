"""Restrict the deposited Ranis data to compatible published 1240K coordinates for a marker-set sensitivity analysis."""
import argparse
from collections import Counter
from itertools import zip_longest
import json
from pathlib import Path


def prepare(panel, source, genotypes, out):
    refs = {}
    with panel.open("rb") as bim:
        for raw in bim:
            chrom, _, _, pos, a, b = raw.split()
            refs.setdefault((chrom, pos), set()).add(tuple(sorted([a,b])))
    out.mkdir(parents=True, exist_ok=False)
    counts = Counter()
    with source.open("rb") as snps, genotypes.open("rb") as calls, (out/"subset.snp").open("xb") as sg, (out/"subset.geno").open("xb") as gg:
        for s, g in zip_longest(snps, calls):
            if s is None or g is None:
                raise ValueError("SNP and genotype row count mismatch")
            _, chrom, _, pos, a, b = s.split()
            alleles = refs.get((chrom,pos))
            counts["source_rows"] += 1
            if alleles is None:
                continue
            counts["overlapping_coordinates"] += 1
            if len(alleles) != 1 or tuple(sorted([a,b])) not in alleles:
                counts["excluded_ambiguous_or_different_alleles"] += 1
                continue
            # Both data files use hg19. Retain the original Ranis calls and map.
            sg.write(s)
            gg.write(g)
            counts["retained"] += 1
    (out/"markers.json").write_text(json.dumps(counts,indent=2)+"\n")
    if not counts["retained"]:
        raise ValueError("No compatible 1240K positions")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["panel","source","genotypes","out"]:
        p.add_argument("--"+flag,type=Path,required=True)
    a = p.parse_args()
    prepare(a.panel,a.source,a.genotypes,a.out)
