"""Compare independent assembly data to represented repeat lengths; keep subject-level data private."""
import csv
from collections import Counter
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def supplement(root):
    with ZipFile(next((root/"refs").glob("*.docx"))) as z:
        xml = ET.fromstring(z.read("word/document.xml"))
    ns = {"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tables = [[["".join(c.itertext()) for c in row.findall("w:tc",ns)]
               for row in table.findall("w:tr",ns)] for table in xml.findall(".//w:tbl",ns)]
    interruption, sizes = [t[1:] for t in tables]
    outcomes = Counter()
    for locus, motif, assembly, eh in sizes:
        a,b = (sorted(map(int,x.split("/"))) for x in (assembly,eh))
        delta = [abs(x-y) for x,y in zip(a,b)]
        assert len(a) == len(b) == 2
        outcomes["assembly_alleles_exact"] += delta.count(0)
        outcomes["genotypes_exact"] += a == b
        outcomes["one_unit_difference"] += max(delta) == sum(delta) == len(motif)
        outcomes["multiple_unit_difference"] += max(delta) > len(motif)
    annotated = [allele for row in interruption for allele in row[-1].split("/")]
    outcomes.update(dict(assembly_genotypes=len(sizes),assembly_alleles=2*len(sizes),
                         FMR1_subjects=len(interruption),FMR1_structure_cells=len(annotated),
                         FMR1_unascertainable=sum("ascertained" in a for a in annotated),
                         reported_FMR1_TP_PCR_AGG_agreement=38,reported_FMR1_TP_PCR_denominator=44))
    return dict(outcomes)


def hg002_truth(root):
    d = root/"hg002/truth"
    sequences = {rec.split("\n",1)[0]: "".join(rec.splitlines()[1:]) for rec in
                 (d/"region-flanks.fa").read_text().split(">") if rec}
    tier = list(csv.reader((d/"truth-tier1.bed.rows").open(),delimiter="\t"))
    variants = list(csv.reader((d/"truth-repeat.vcf.rows").open(),delimiter="\t"))
    result, reasons = {}, {}
    for locus in json.loads((d/"catalog.json").read_text()):
        name = locus["LocusId"]
        if "Repeat" not in str(locus["VariantType"]): continue
        if not isinstance(locus["ReferenceRegion"],str):
            reasons[name] = "compound locus"; continue
        chrom,lo,hi = re.split("[:-]",locus["ReferenceRegion"])
        lo,hi = int(lo)-20,int(hi)+20
        if not any(t[0]==chrom and int(t[1])<=lo and int(t[2])>=hi for t in tier):
            reasons[name] = "outside continuous Tier1 with 20-bp flanks"; continue
        reference = sequences[f"{chrom}:{lo+1}-{hi}"].upper()
        motif = re.fullmatch(r"\(([ACGT]+)\)\*",locus["LocusStructure"])[1]
        haps = []
        for ph in (0,1):
            seq = list(reference)
            for f in sorted((f for f in variants if f),key=lambda f:int(f[1]),reverse=True):
                pos = int(f[1])-1
                if f[0]!=chrom or pos<lo or pos+len(f[3])>hi: continue
                sample = dict(zip(f[8].split(":"),f[9].split(":")))
                assert sample["FT"]=="PASS" and f[6]=="PASS" and "|" in sample["GT"]
                allele = int(sample["GT"].split("|")[ph])
                i = pos-lo
                assert "".join(seq[i:i+len(f[3])])==f[3]
                if allele: seq[i:i+len(f[3])] = f[4].split(",")[allele-1]
            hits = re.findall(f"(?:{motif})+", "".join(seq))
            haps.append(max(map(len,hits))//len(motif))
        result[name]=sorted(haps)
    return result, reasons
