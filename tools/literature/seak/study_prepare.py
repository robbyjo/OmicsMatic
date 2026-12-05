"""Prepare observed GEUVADIS transcript-usage and SNPassoc asthma inputs for SEAK validation."""
import argparse
import csv
import gzip
import io
import json
import re
import subprocess
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from study_references import BIOC, CRAN, ensure


ASTHMA_MARKERS = ["rs714588","rs1023555","rs898070"]


def tsv(path, header, rows):
    with path.open("w",encoding="utf-8",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def table(package,name):
    member = package.extractfile("GeuvadisTranscriptExpr/inst/extdata/"+name)
    return csv.reader(io.TextIOWrapper(member,encoding="utf-8"),delimiter="\t")


def protein_coding(gtf, interest):
    result = set()
    with gzip.open(gtf,"rt") as stream:
        for line in stream:
            if not line.startswith("chr19\t"):
                continue
            fields=line.rstrip("\n").split("\t")
            if fields[2]!="gene" or 'gene_type "protein_coding"' not in fields[8]:
                continue
            g=re.search(r'gene_id "([^"]+)"',fields[8]).group(1)
            if g in interest:
                result.add(g)
    if not result:
        raise ValueError("No release-12 protein-coding GEUVADIS genes matched")
    return result


def geuvadis(originals, output):
    with tarfile.open(ensure(originals,BIOC),"r:gz") as package:
        subset={r[0] for r in table(package,"gene_id_subset.txt")}
        allowed=protein_coding(ensure(originals,"gencode.v12.annotation.gtf.gz"),subset)
        # BED starts are zero-based; the genotype table has one-based inclusive SNP coordinates.
        bounds={r[3]:(int(r[1])+1,int(r[2])) for r in table(package,"genes_chr19.bed") if r[3] in allowed}
        quant=table(package,"TrQuantCount_CEU_chr19.tsv")
        samples=next(quant)[2:]
        if len(samples)!=len(set(samples)):
            raise ValueError("Duplicate GEUVADIS expression donor")
        expr=defaultdict(list)
        for tid,g,*counts in quant:
            if g in bounds:
                expr[g].append((tid,np.array(counts,dtype=float)))
        snps=table(package,"genotypes_CEU_chr19.tsv")
        header=next(snps)
        if set(header[4:])!=set(samples) or len(samples)!=len(header[4:]):
            raise ValueError("GEUVADIS genotype and expression samples differ")
        order=[header[4:].index(s) for s in samples]
        rare=defaultdict(list)
        common=defaultdict(list)
        for row in snps:
            pos=int(row[1]); ids=[g for g,(lo,hi) in bounds.items() if lo<=pos<=hi]
            if not ids:
                continue
            dosage=np.array(row[4:],dtype=int)[order]
            if np.any((dosage<0)|(dosage>2)):
                continue
            ac=int(dosage.sum()); total=2*len(samples)
            if ac>total/2:
                dosage=2-dosage; ac=total-ac
            if ac<2:
                continue
            record=(row[3],ac,dosage)
            dest=rare if ac/total<=0.05 else common
            for g in ids:
                dest[g].append(record)
    cases={}
    for g in sorted(bounds):
        transcripts=expr[g]
        if len(transcripts)<2 or len(rare[g])<2 or not common[g]:
            continue
        # Highest total abundance; the transcript ID resolves exact ties without consulting genotypes.
        tid,counts=sorted(transcripts,key=lambda t:(-t[1].sum(),t[0]))[0]
        gene_total=sum(row[1] for row in transcripts)
        if np.any(gene_total<=0):
            continue
        y=counts/gene_total
        if np.ptp(y)==0:
            continue
        common_id, common_mac, common_dosage = sorted(common[g],key=lambda r:(-r[1],r[0]))[0]
        gens=sorted(rare[g],key=lambda r:r[0])
        name="geuvadis-"+str(len(cases)+1)
        dest=output/name;dest.mkdir()
        tsv(dest/"samples.tsv",["sample_id","phenotype"],zip(samples,map(repr,map(float,y))))
        m=np.array([r[2] for r in gens],dtype=int).T
        tsv(dest/"scores.tsv",["sample_id"]+[r[0] for r in gens],([s]+list(v) for s,v in zip(samples,m)))
        tsv(dest/"sets.tsv",["set_id","feature_id"],((g,r[0]) for r in gens))
        tsv(dest/"condition.tsv",["sample_id",common_id],zip(samples,common_dosage))
        cases[name]={"trait":"quantitative","gene":g,"transcript":tid,"samples":len(samples),
                     "features":len(gens),"mac_range":[min(r[1] for r in gens),max(r[1] for r in gens)],
                     "common_mac":common_mac,"covariates":[]}
        if len(cases)==3:
            break
    if len(cases)!=3:
        raise ValueError("Insufficient complete loci for the prespecified GEUVADIS benchmark")
    return cases


def asthma(originals, output, country_diagnostic=False):
    archive=ensure(originals,CRAN)
    # R is used only to decode the released base-R dataset. No software-package installation is required.
    with tarfile.open(archive) as package:
        data=package.extractfile("SNPassoc/data/asthma.rda").read()
    r='con <- gzcon(file("stdin","rb")); load(con); close(con); write.table(asthma,stdout(),sep="\\t",row.names=FALSE,quote=FALSE,na="NA")'
    decoded=subprocess.check_output(["Rscript","--vanilla","-e",r],input=data)
    rows=list(csv.DictReader(io.StringIO(decoded.decode()),delimiter="\t"))
    selected=[(str(i),row) for i,row in enumerate(rows,1)
              if all(row[c] not in ("","NA") for c in ASTHMA_MARKERS+["age","gender","country","casecontrol"])]
    countries=sorted({row["country"] for _,row in selected})
    extra=countries[1:] if country_diagnostic else []
    covariates=["age_centered","male"]+["country_"+str(i) for i in range(1,len(extra)+1)]
    center=float(np.mean([float(row["age"]) for _,row in selected]))
    group=[int(row["casecontrol"]) for _,row in selected]
    if set(group)!={0,1}:
        raise ValueError("Unexpected asthma encoding")
    calls={}
    for marker in ASTHMA_MARKERS:
        alleles=Counter(char for _,row in selected for char in row[marker])
        if len(alleles)!=2 or sum(alleles.values())!=2*len(selected):
            raise ValueError("Unexpected diploid biallelic asthma genotype")
        minor=min(alleles,key=lambda allele:(alleles[allele],allele))
        calls[marker]=[row[marker].count(minor) for _,row in selected]
    dest=output/"asthma";dest.mkdir()
    tsv(dest/"samples.tsv",["sample_id","phenotype"]+covariates,
        ([i,row["casecontrol"],repr(float(row["age"])-center),int(row["gender"]=="Males")]+[int(row["country"]==label) for label in extra] for i,row in selected))
    tsv(dest/"scores.tsv",["sample_id"]+ASTHMA_MARKERS,
        ([i]+[calls[marker][j] for marker in ASTHMA_MARKERS] for j,(i,_) in enumerate(selected)))
    tsv(dest/"sets.tsv",["set_id","feature_id"],(("asthma_three_marker_set",m) for m in ASTHMA_MARKERS))
    return {"trait":"binary","samples":len(selected),"available":len(rows),"cases":sum(group),"controls":len(group)-sum(group),
            "features":len(calls),"covariates":covariates}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals",type=Path);p.add_argument("new_output",type=Path);p.add_argument("--country-diagnostic",action="store_true");a=p.parse_args()
    a.new_output.mkdir()
    cases={} if a.country_diagnostic else geuvadis(a.originals,a.new_output)
    cases["asthma"]=asthma(a.originals,a.new_output,a.country_diagnostic)
    (a.new_output/"cases.json").write_text(json.dumps(cases,indent=2)+"\n")
