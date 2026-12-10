"""Prepare a public measured-expression benchmark at independently ranked P212 cis-eQTL loci."""
import argparse
import csv
import gzip
import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

WINDOW = 1000000
CANDIDATE_BINS = 64
GENES = 8
LEAD_SHA = "73f36ca2f028b7baec78f21c7a09387ba16983aab835a71037e028a8d0a217a4"

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def read_variants(path):
    variants = []
    with path.open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom,pos,vid,ref,alt,qual,passed,info = line.rstrip().split("\t")
            if chrom!="chr18" or passed!="PASS" or not set(ref+alt)<=set("ACGT"):
                continue
            values = dict(item.split("=",1) for item in info.split(";") if "=" in item)
            af=float(values["AF"])
            if .05<=af<=.95:
                variants.append((int(pos),vid,ref,alt))
    return variants

def run(*args, output=None):
    subprocess.run([str(x) for x in args],stdout=output,check=True)

def prepare(inputs,out):
    leads = inputs/"P212-leads.txt"
    if digest(leads)!=LEAD_SHA:
        raise ValueError("Wrong P212 lead table")
    out.mkdir()
    with gzip.open(next(inputs.glob("*expression.bed.gz")),"rt") as f:
        r=csv.reader(f,delimiter="\t")
        hdr=next(r)
        expr={row[3].split(".")[0]:row for row in r if row[0]=="chr18"}
    target=defaultdict(list)
    with leads.open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            if row["Chr"]=="18" and row["Gene"] in expr:
                target[row["Gene"]].append(row)
    genes=sorted(target,key=lambda g:(-len(target[g]),g))[:GENES]
    if len(genes)!=GENES:
        raise ValueError("Too few study genes with expression")
    prefix=next(inputs.glob("*.pgen")).with_suffix("")
    vs=read_variants(Path(str(prefix)+".pvar"))
    included=set()
    info={}
    for g in genes:
        midpoint=int(expr[g][2])
        span=[v for v in vs if abs(v[0]-midpoint)<=WINDOW]
        if not span: raise ValueError(f"No polymorphic cis variants for {g}")
        published={(int(r["Position"]),*sorted([r["EA"],r["NEA"]])) for r in target[g]}
        hit=[v for v in span if (v[0],*sorted(v[2:4])) in published]
        # Nearest eligible variant to the midpoint of each equally wide physical bin.
        # Ties favor the lower position, then lexicographic variant identity.
        bins={}
        low=midpoint-WINDOW
        for v in span:
            index=min(CANDIDATE_BINS-1,(v[0]-low)*CANDIDATE_BINS//(2*WINDOW))
            center=low+(index+.5)*2*WINDOW/CANDIDATE_BINS
            order=(abs(v[0]-center),v)
            if index not in bins or order<bins[index]:
                bins[index]=order
        chosen={x[1] for x in bins.values()}|set(hit)
        included.update(chosen)
        info[g]={"symbol":target[g][0]["Gene symbol"],"versioned_expression_id":expr[g][3],
                 "tss":midpoint,"published_muscle_signals":len(target[g]),"available_published_leads":len(hit),
                 "individual_selection":len(chosen)}
    ordered=sorted(included)
    ids=out/"variant-ids.txt"
    ids.write_text("".join(v[1]+"\n" for v in ordered))
    if len({v[1] for v in ordered})!=len(ordered):
        raise ValueError("Duplicate PVAR identities")
    with next(inputs.glob("*covariates.txt")).open() as f:
        covhdr=f.readline().split()
        cov=[line.split() for line in f]
    with Path(str(prefix)+".psam").open() as f:
        sample_ids=[x["#IID"] for x in csv.DictReader(f,delimiter="\t")]
    samples=hdr[4:]
    if len(samples)!=445 or len(set(samples))!=445 or set(samples)!=set(covhdr) or set(samples)!=set(sample_ids):
        raise ValueError("Expression, genotype and covariates must identify the same 445 donors")
    # Fixed, balanced partition independent of phenotypes and genotype values.
    samples=sorted(samples,key=lambda x:hashlib.sha256(("APEX-GEUVADIS-v1|"+x).encode()).digest())
    gene_order=sorted(genes,key=lambda g:(int(expr[g][1]),g))
    partitions={}
    for i,part in enumerate(("A","B")):
        folder=out/part
        folder.mkdir()
        sample=sorted(samples[i::2])
        js=[hdr.index(x) for x in sample]
        ks=[covhdr.index(x)+1 for x in sample]
        keep=folder/"keep.txt"
        keep.write_text("#IID\n"+"\n".join(sample)+"\n")
        with (folder/"expression.bed").open("w") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n")
            w.writerow(["#chr","start","end","gene_name",*sample])
            for g in gene_order:
                w.writerow(["18",*expr[g][1:3],g,*[expr[g][j] for j in js]])
        run("bgzip",folder/"expression.bed")
        run("tabix","-p","bed",folder/"expression.bed.gz")
        with (folder/"cov.tsv").open("w") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n")
            w.writerow(["#ID",*sample])
            for row in cov:
                w.writerow([row[0],*[row[k] for k in ks]])
        run("plink2","--threads","2","--memory","768","--pfile",prefix,"--keep",keep,
            "--extract",ids,"--export","vcf","bgz","id-paste=iid","--out",folder/"geno")
        run("tabix","-p","vcf",folder/"geno.vcf.gz")
        partitions[part]={"donors":len(sample),"covariates":len(cov),
            "genotype_vcf_sha256":digest(folder/"geno.vcf.gz"),"bed_sha256":digest(folder/"expression.bed.gz"),
            "covariate_sha256":digest(folder/"cov.tsv"),"sample_set_sha256":digest(keep)}
    for g in genes:
        info[g]["all_selected_variants_in_window"]=sum(abs(v[0]-info[g]["tss"])<=WINDOW for v in ordered)
    return {"p212_source_sha256":LEAD_SHA,"tool":"PLINK2","selection":"Top eight genes by independently published P212 signal count, ties by Ensembl ID. All available published common leads plus nearest common variant to midpoint of each of 64 equal physical bins in +/-1 Mb.",
            "unique_variants":len(ordered),"genes":info,"partitions":partitions,"window_bp":WINDOW,
            "input_sha256":{p.name:digest(p) for p in sorted(inputs.iterdir())},
            "covariates":[r[0] for r in cov],"scope":"Two nonoverlapping, balanced partitions of one measured public lymphoblastoid cell-line study."}

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("receipt",type=Path)
    a=parser.parse_args()
    data=prepare(a.inputs,a.output)
    with a.receipt.open("x") as f:
        json.dump(data,f,indent=2);f.write("\n")
