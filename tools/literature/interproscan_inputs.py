"""Build the small release-validation protein panels from the named public crop deposits."""
from collections import defaultdict
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import zlib

CODE = dict(zip(map("".join,itertools.product("TCAG",repeat=3)),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
COMP = str.maketrans("ACGT","TGCA")


def records(path):
    name,seq=None,[]
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.startswith(">"):
                if name: yield name,"".join(seq)
                name,seq=line[1:].split()[0],[]
            else: seq.append(line.strip().upper())
    if name: yield name,"".join(seq)


def translate(dna):
    if len(dna)%3 or set(dna)-set("ACGT"): return ""
    aa="".join(CODE[dna[i:i+3]] for i in range(0,len(dna),3))
    return aa[:-1] if aa.startswith("M") and aa.endswith("*") and "*" not in aa[:-1] else ""


def wheat():
    # Both source prefixes begin at byte zero. Discard their trailing partial lines.
    data=zlib.decompressobj(31).decompress(Path("Kronos.genome-prefix.gz.part").read_bytes())
    lines=data[:data.rfind(b"\n")].splitlines()
    assert lines.pop(0)==b">1A" and not any(x.startswith(b">") for x in lines)
    chromosome=b"".join(lines).decode().upper()
    g=Path("Kronos.annotation-prefix.gff3.part").read_bytes()
    models=defaultdict(list)
    for raw in g[:g.rfind(b"\n")].decode().splitlines():
        c,s,feature,start,end,score,strand,phase,attrs=raw.split("\t")
        if c=="1A" and feature=="CDS" and int(end)<len(chromosome):
            names=dict(x.split("=",1) for x in attrs.split(";") if x)
            for name in names["Parent"].split(","):
                models[name].append((int(start)-1,int(end),strand,int(phase)))
    for name,segments in models.items():
        reverse=segments[0][2]=="-"
        segments.sort(reverse=reverse)
        if segments[0][3]!=0: continue
        seq=""
        for start,end,strand,phase in segments:
            if phase!=(-len(seq))%3: break
            part=chromosome[start:end]
            seq+=part.translate(COMP)[::-1] if reverse else part
        else: yield name,translate(seq)


def panel(name,seqs):
    selected={}
    seen=set()
    for gene,seq in seqs:
        if 80<=len(seq)<=800 and not (set(seq)-set("ACDEFGHIKLMNPQRSTVWY")) and seq not in seen:
            seen.add(seq)
            selected[gene]=seq
            if len(selected)==12: break
    if len(selected)!=12: raise ValueError("Expected 12 distinct eligible proteins for "+name)
    with Path(name+".faa").open("x") as f:
        for gene,seq in selected.items(): f.write(f">{gene}\n{seq}\n")
    return {gene:dict(residues=len(seq),md5=hashlib.md5(seq.encode()).hexdigest()) for gene,seq in selected.items()}


if __name__=="__main__":
    panels={
        "millet":panel("millet",((gene,translate(seq)) for gene,seq in records("BC264.genome.cds.fa.gz"))),
        "wheat":panel("wheat",wheat()),
        "cucumber":panel("cucumber",records("GCF_000004075.3_Cucumber_9930_V3_protein.faa.gz"))}
    Path("protein-panels.json").write_text(json.dumps(panels,indent=2)+"\n")
