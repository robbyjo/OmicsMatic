#!/usr/bin/env python3
"""Prepare an independent R003 public-reference BGEN using published TERT locus 166 markers."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import urllib.request
import zipfile
from pathlib import Path
from xml.etree import ElementTree

WORKBOOK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11387196.1/41588_2024_1884_MOESM4_ESM.xlsx"
WORKBOOK_SHA256 = "06a184d1ce1ad1d913afe58160086e8c2ae295c4ab4d84d51778cc34875545ee"
VCF = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
       "working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr5."
       "filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
ANCHOR = 1285859
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"

def digest(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def sheet(book, name):
    with zipfile.ZipFile(book) as z:
        wb=ElementTree.fromstring(z.read("xl/workbook.xml"))
        rels=ElementTree.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        names={r.get("Id"):r.get("Target").lstrip("/") for r in rels}
        selected=next(n for n in wb.iter(NS+"sheet") if n.get("name")==name)
        dest=names[selected.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
        if not dest.startswith("xl/"):
            dest="xl/"+dest
        strings=["".join(c.itertext()) for c in ElementTree.fromstring(z.read("xl/sharedStrings.xml"))]
        rows=[]
        for row in ElementTree.fromstring(z.read(dest)).iter(NS+"row"):
            fields={}
            for c in row.iter(NS+"c"):
                value=c.find(NS+"v")
                if value is not None:
                    col="".join(i for i in c.get("r") if i.isalpha())
                    fields[col]=strings[int(value.text)] if c.get("t")=="s" else value.text
            if fields:
                rows.append(fields)
    return rows[1:]

def prepare(args):
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    book=args.workbook.resolve() if args.workbook else out/"supplement.xlsx"
    if not args.workbook:
        urllib.request.urlretrieve(WORKBOOK,book)
    if digest(book)!=WORKBOOK_SHA256:
        raise ValueError("Supplementary workbook checksum differs")
    records={}
    for r in sheet(book,"ST5 GWAS"):
        if r.get("G")=="166":
            key=int(r["C"]),r["D"],r["E"],r["F"]
            records.setdefault(key,set()).add("ST5:"+r["A"])
    for r in sheet(book,"ST6 COJO PC1 PC2"):
        if r.get("A")=="166":
            key=int(r["E"]),r["D"],r["F"],r["G"]
            records.setdefault(key,set()).add("ST6:"+r["B"])
    if len(records)!=25:
        raise ValueError("Expected 25 distinct published loci/ID/allele keys")
    regions=[("chr5",ANCHOR-10000,ANCHOR+10000)]+[("chr5",p,p) for p,_,_,_ in records]
    intervals=out/"ranges.tsv"
    intervals.write_text("".join(f"{c}\t{a}\t{b}\n" for c,a,b in sorted(regions)))
    raw=out/"source.vcf.gz"
    subprocess.run([args.bcftools,"view","--no-version","--regions-overlap","0","-R",intervals,
                    "-Oz","-o",raw,VCF],cwd=out,check=True)
    matched=[]
    typed=out/"annotated.vcf"
    count=0
    with gzip.open(raw,"rt") as src,typed.open("w") as target:
        for line in src:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    samples=len(line.rstrip().split("\t"))-9
                target.write(line)
                continue
            row=line.rstrip("\n").split("\t")
            count+=1
            for pos,rsid,a0,a1 in records:
                if pos==int(row[1]) and {row[3],row[4]}=={a0,a1}:
                    matched.append({"source_id":row[2],"rsid":rsid,"position":pos,
                                    "ref":row[3],"alt":row[4],"A0":a0,"A1":a1})
                    row[2]=rsid
            target.write("\t".join(row)+"\n")
    ids={r["rsid"] for r in matched}
    if "rs7705526" not in ids or len(ids)!=len(matched):
        raise ValueError("Ambiguous or missing index-marker mapping")
    prefix=out/"reference"
    subprocess.run([args.plink2,"--vcf",typed,"--export","bgen-1.2","bits=16","ref-first",
                    "--out",prefix,"--threads","2"],cwd=out,check=True)
    (out/"reported-rsids.txt").write_text("".join(k[1]+"\n" for k in sorted(records)))
    result={"samples":samples,"variants":count,"locus":166,"build":"GRCh38","sentinel":"rs7705526",
            "matched":matched,"unmatched":[r[1] for r in sorted(records) if r[1] not in ids],
            "workbook_sha256":digest(book),"vcf_sha256":digest(raw),
            "bgen_sha256":digest(prefix.with_suffix(".bgen"))}
    (out/"provenance.json").write_text(json.dumps(result,indent=2)+"\n")
    print(f"{samples} samples, {count} variants, {len(ids)} matched study marker-allele keys")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook",type=Path,help="Previously downloaded, unchanged paper workbook")
    parser.add_argument("--bcftools",default="bcftools")
    parser.add_argument("--plink2",default="plink2")
    parser.add_argument("--out",type=Path,required=True,help="New local directory")
    prepare(parser.parse_args())
