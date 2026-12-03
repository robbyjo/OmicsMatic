"""Generate a reproducible diploid assembly control from the deposited mouse chr19 haplotypes."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def chromosome(archive, name):
    sequence = []
    active = False
    with gzip.open(archive, "rt") as source:
        for line in source:
            if line.startswith(">"):
                if active:
                    break
                active = line[1:].split()[0] == name
            elif active:
                sequence.append(line.strip().upper())
    if not sequence:
        raise ValueError(f"Missing {name} in {archive}")
    return "".join(sequence)


def fasta(path, name, seq):
    path.write_text(f">{name}\n" + "\n".join(seq[i:i+80] for i in range(0,len(seq),80)) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("c57", type=Path)
    p.add_argument("cast", type=Path)
    p.add_argument("minimap2")
    p.add_argument("out", type=Path)
    p.add_argument("--shared-tracts", action="store_true",
                   help="Copy two 45 kb tracts between parental templates to exercise graph branches")
    args = p.parse_args()
    dest = args.out
    dest.mkdir()
    a = chromosome(args.c57, "OZ077260.1")[33500000:34500000]
    b = chromosome(args.cast, "OZ077279.1")
    fasta(dest/"parent1.fa", "C57", a)
    fasta(dest/"cast-chr19.fa", "CAST_chr19", b)
    hits = subprocess.check_output([args.minimap2,"-cx","asm5","--secondary=no",
                                    str(dest/"cast-chr19.fa"),str(dest/"parent1.fa")],text=True)
    (dest/"homology.paf").write_text(hits)
    blocks = sorted((f for f in (s.split("\t") for s in hits.splitlines())
                     if f[4] == "+" and int(f[11]) == 60 and int(f[10]) >= 20000),
                    key=lambda f:int(f[2]))
    if len(blocks) < 2:
        raise ValueError("Expected multiple high-confidence collinear anchors")
    for left,right in zip(blocks,blocks[1:]):
        if int(left[3]) > int(right[2]) or int(left[8]) > int(right[7]):
            raise ValueError("Overlapping or out-of-order anchors")
    first,last = blocks[0],blocks[-1]
    qstart,qend = int(first[2]),int(last[3])
    start,end = int(first[7]),int(last[8])
    if qend-qstart < 800000 or not 0.9 < (end-start)/(qend-qstart) < 1.1:
        raise ValueError("Insufficient ortholog span")
    a = a[qstart:qend]
    fasta(dest/"parent1.fa","C57",a)
    b = b[start:end]
    tracts = []
    if args.shared_tracts:
        for f in blocks:
            q,t = int(f[2])-qstart, int(f[7])-start
            if min(int(f[3])-int(f[2]),int(f[8])-int(f[7])) < 65000 or q < 60000:
                continue
            if tracts and q - tracts[-1][0] < 200000:
                continue
            q,t = q+5000,t+5000
            b = b[:t]+a[q:q+45000]+b[t+45000:]
            tracts.append([q,t,45000])
            if len(tracts)==2:
                break
        if len(tracts)!=2:
            raise ValueError("Two separated parental anchors are required for the shared-tract control")
    fasta(dest/"parent2.fa","CAST",b)
    rng = random.Random(25371)
    if set(a+b) - set("ACGT"):
        raise ValueError("Unexpected non-ACGT base in control region")
    for library,coverage,low,high in [("hifi",38,15000,22000),("nano",20,75000,110000)]:
        with (dest/(library+".fa")).open("w") as out:
            for parent,sequence in enumerate((a,b),1):
                bases = reads = 0
                while bases < coverage * len(sequence):
                    size = rng.randint(low,high)
                    pos = rng.randrange(len(sequence)-size+1)
                    read = sequence[pos:pos+size]
                    if rng.getrandbits(1):
                        read = read.translate(COMPLEMENT)[::-1]
                    reads += 1
                    bases += size
                    out.write(f">{library}_{parent}_{reads}\n{read}\n")
    info = {"coordinates":"zero-based half-open","C57":["OZ077260.1",33500000+qstart,33500000+qend],
            "CAST":["OZ077279.1",start,end],"seed":25371,"read_model":"error-free random fragments in both orientations",
            "shared_tracts_c57_offset_cast_offset_length":tracts,
            "parent_sequence_sha256":[hashlib.sha256(s.encode()).hexdigest() for s in (a,b)]}
    (dest/"truth.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__ == "__main__":
    main()
