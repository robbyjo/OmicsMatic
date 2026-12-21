# SPDX-License-Identifier: GPL-3.0-or-later
"""Historical original and deterministic hard-call panels used by verify.py."""
import csv
import hashlib
from pathlib import Path
import random
import subprocess

ARCHIVE = "https://s3.amazonaws.com/plink1-assets/plink_win64_20231018.zip"
ARCHIVE_SHA256 = "fbed187dd72f5230b362de894ff394d729b1d607850a373305a76c05bc16c43e"
PLINK_SHA256 = "9aa2fcc6bc452370552991e429f5fafe553348a8fcca8c8efb7eaf8ea335ad90"
VERSION = "PLINK v1.90b7.1 64-bit (18 Oct 2023)"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, records):
    with path.open("w", newline="", encoding="utf-8") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(records)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def panel(base, protein):
    # The genotypes and phenotypes are simulated. Dosage 2 represents BIM A1/A1.
    rng = random.Random(901)
    n = 1260 if protein else 257
    base.mkdir()
    families = []
    traits = {
        "P1|NP1": [int(i < 320) for i in range(n)],
        "P1|NP2": [int(2 <= i < 322) for i in range(n)],
        "P2|NP1": [int(i%3 == 0) for i in range(n)],
        "P3|NP3": [int(i < 1196) for i in range(n)]
    }
    for i in range(n):
        # Several nonfounders and a mix of unknown sex and absent phenotype in the FAM panel.
        parents = ("I0","I1") if not protein and 2 <= i < 16 else ("0","0")
        sex = 0 if not protein and i%13 == 0 else 1+i%2
        pheno = -9 if protein or i%17 == 0 else 1+int(i%3 == 0)
        families.append(("F",f"I{i}",*parents,sex,pheno))
    write(base/"test.fam", families)
    missing = {**traits,"P4|NP5":[int(i < 1197) for i in range(n)],"P5|NP1":[0]*n}
    if protein:
        write(base/"flags.tsv",[["FID","IID",*missing]] +
              [["F",f"I{i}",*(x[i] for x in missing.values())] for i in reversed(range(n))])
        for k,mask in enumerate(traits.values()):
            write(base/f"p{k}.txt", (("F",f"I{i}",v+1) for i,v in enumerate(mask)))

    markers, payload = [], bytearray([0x6c,0x1b,1])
    def add(chrom, bp, genotypes):
        markers.append((chrom,f"v{len(markers)}",0,bp,"A","G"))
        for start in range(0,n,4):
            payload.append(sum({2:0,1:2,0:3,-1:1}[x] << (2*j)
                               for j,x in enumerate(genotypes[start:start+4])))

    for i in (0,1,2,-1):
        add(1,len(markers)+1,[i]*n)
    if protein:
        a = traits["P1|NP1"]
        # Exactly at and immediately outside the inclusive 10 Mb window.
        add(1,100,[2*x for x in a])
        add(1,10000100,[2*x for x in a])
        add(1,10000101,[2*x for x in a])
        add(1,10000102,[2*x for x in traits["P2|NP1"]])
        add(2,100,[2*x for x in traits["P1|NP2"]])
    for c in (*range(2,27),):
        for j in range(32):
            prob = (j+1)/34
            gt = [(-1 if rng.random()<.018 else int(rng.random()<prob)+int(rng.random()<prob))
                  for _ in range(n)]
            add(c,200+j*51,gt)
    write(base/"test.bim",markers)
    (base/"test.bed").write_bytes(payload)
    return list(traits) if protein else ["FAM"]


def original(plink, directory, protein, k, keep):
    label = f"upstream{k}-keep{int(keep)}"
    options = [plink,"--bfile","test","--model","fisher","--memory","128","--threads","1","--out",label]
    if keep:
        options.append("--keep-allele-order")
    if protein:
        options.extend(["--pheno",f"p{k}.txt"])
    subprocess.run(options,cwd=directory,check=True,stdout=subprocess.DEVNULL)
    path = directory/(label+".model")
    tests = {}
    with path.open(encoding="ascii") as lines:
        require(next(lines).split()==["CHR","SNP","A1","A2","TEST","AFF","UNAFF","P"],"Original header")
        for line in lines:
            chrom,snp,a1,a2,model,cases,controls,p = line.split()
            if model in ("DOM","REC"):
                key = snp,model
                require(key not in tests,"Duplicate original model")
                tests[key] = (chrom,a1,a2,cases,controls,p)
    return tests,sha(path)
