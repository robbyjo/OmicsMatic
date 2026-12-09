#!/usr/bin/env python3
"""Prepare a defined software benchmark from observed public genotypes and a seeded simulated binary phenotype."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import random

EXPECTED = {"vcf": "56edb13c187d0038f5aafaed5082f154888bf3751275183d846ff21269c458cd",
            "panel": "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858"}
SEED = 260912
COUNT = 128


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("vcf","panel","out"):
        p.add_argument("--"+k, required=True, type=Path)
    a = p.parse_args()
    for key, digest in EXPECTED.items():
        assert sha(getattr(a, key)) == digest, key
    a.out.mkdir(mode=0o700)
    with a.panel.open() as f:
        meta = {r["sample"]:r for r in csv.DictReader(f, delimiter="\t")}
    rows = []
    with gzip.open(a.vcf, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM"):
                ids = cols[9:]
                assert len(ids) == 503 and len(set(ids)) == len(ids)
                assert all(meta[i]["super_pop"] == "EUR" for i in ids)
                continue
            chrom, pos, rid, ref, alt = cols[:5]
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            gi = cols[8].split(":").index("GT")
            gt = [t.split(":")[gi].replace("|","/") for t in cols[9:]]
            if any(t not in {"0/0","0/1","1/0","1/1"} for t in gt):
                continue
            dose = [t.count("1") for t in gt]
            af = sum(dose) / (2*len(dose))
            if min(af,1-af) < 0.10:
                continue
            rows.append((chrom, pos, rid, ref, alt, dose))
            if len(rows) == COUNT:
                break
    assert len(rows) == COUNT
    rng = random.Random(SEED)
    sex_cov = [int(meta[i]["gender"] == "female") for i in ids]
    modifier = [int(rng.random() < 0.30) for _ in ids]
    y = []
    for dosage, sex, m in zip(rows[0][-1], sex_cov, modifier):
        logit = -1.0 + 0.55*dosage + 0.30*sex + 0.45*m - 0.9*dosage*m
        y.append(int(rng.random() < 1/(1+math.exp(-logit))))
    sample = a.out/"cohort.sample"
    with sample.open("w",newline="\n") as f:
        print("ID_1 ID_2 missing synthetic_case sex_cov modifier",file=f)
        print("0 0 0 B D D",file=f)
        for i, b, s, m in zip(ids,y,sex_cov,modifier):
            print(i,i,0,b,s,m,file=f)
    one_hot = ["1 0 0","0 1 0","0 0 1"]
    with (a.out/"cohort.gen").open("w",newline="\n") as gen, (a.out/"cohort.vcf").open("w",newline="\n") as vcf:
        print("##fileformat=VCFv4.2",file=vcf)
        print("##contig=<ID=3>",file=vcf)
        print('##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities from observed calls">',file=vcf)
        print("\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids]),file=vcf)
        for chrom, pos, rid, ref, alt, dose in rows:
            print(chrom,rid,rid,pos,ref,alt,*(one_hot[i] for i in dose),file=gen)
            print("\t".join([chrom,pos,rid,ref,alt,".","PASS",".","GP",*(one_hot[i].replace(" ",",") for i in dose)]),file=vcf)
    with (a.out/"exclude-a.txt").open("w",newline="\n") as f:
        print(*ids[::37],sep="\n",file=f)
    with (a.out/"exclude-b.txt").open("w",newline="\n") as f:
        print(*ids[::53],sep="\n",file=f)
    info = {"reference_inputs_sha256":EXPECTED,"reference_manifest":"docs/literature/ibdseq/STUDY-REFERENCES.json",
            "samples":len(ids),"variants":len(rows),"synthetic_cases":sum(y),"synthetic_controls":len(y)-sum(y),
            "first_variant":rows[0][2],"first_variant_position":rows[0][1],"seed":SEED,
            "model":"logit(p) = -1 + 0.55*first_variant_ALT_dosage + 0.30*recorded_female + 0.45*synthetic_modifier - 0.9*dosage*modifier; modifier drawn Bernoulli(0.30) before outcomes",
            "genotype_encoding":"observed diploid GT represented by exact one-hot GP",
            "files_sha256":{f.name:sha(f) for f in sorted(a.out.iterdir())}}
    (a.out/"panel-provenance.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__ == "__main__":
    main()
