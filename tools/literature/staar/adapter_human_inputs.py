"""Prepare measured LDLR genotypes, LCL expression and a population-adjusted sex negative control."""
import argparse
from pathlib import Path
import csv
import gzip
import hashlib
import io
import json
import subprocess
import tarfile
import requests

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--work",type=Path,required=True)
p.add_argument("--private-archive",type=Path,required=True)
p.add_argument("--prior-reference-receipt",type=Path,required=True)
p.add_argument("--conservation-reference-receipt",type=Path,help="Use the exact previously retained phyloP response instead of querying UCSC")
o=p.parse_args()
w=o.work.resolve();refs=w/"refs";refs.mkdir(exist_ok=True,parents=True)
def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def load(f):return list(csv.DictReader(f,delimiter="\t"))
def emit(path,header,rows):
    with path.open("w",newline="") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n");out.writerow(header);out.writerows(rows)
restored=[]
for r in json.loads(o.prior_reference_receipt.read_bytes())["files"]:
    if r["name"] not in ("samples.panel","LDLR.b37.1kg.vcf.gz","vep-full-ldlr.json"):continue
    path=refs/r["name"]
    if not path.exists():subprocess.run(["gcloud","--quiet","storage","cp",r["uri"]+"#"+r["generation"],str(path)],check=True)
    assert path.stat().st_size==r["bytes"] and digest(path)==r["sha256"]
    restored.append(r)
vep=json.loads((refs/"vep-full-ldlr.json").read_bytes());alleles={}
for r in vep:
    chrom,bp,_,a,_=r["input"].split();ref,alt=a.split("/")
    tx=[t for t in r.get("transcript_consequences",[]) if t.get("gene_symbol")=="LDLR" and t.get("canonical")==1]
    if tx: alleles[":".join([chrom,bp,ref,alt])]=tx[0]
pos=[int(k.split(":")[1]) for k in alleles]
start,end=min(pos)-1,max(pos)
url=f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=phyloP100wayAll;chrom=chr19;start={start};end={end}"
path=refs/"phyloP100wayAll.ldlr.hg19.json"
if o.conservation_reference_receipt:
    saved=json.loads(o.conservation_reference_receipt.read_bytes())["new_reference"]
    assert saved["file"]==path.name and saved["url"]==url
    if not path.exists():
        subprocess.run(["gcloud","--quiet","storage","cp",saved["uri"]+"#"+saved["generation"],str(path)],check=True)
    assert path.stat().st_size==saved["bytes"] and digest(path)==saved["sha256"]
elif not path.exists():
    response=requests.get(url,timeout=180);response.raise_for_status();path.write_bytes(response.content)
ref=json.loads(path.read_bytes());assert ref["itemsReturned"]==len(ref["phyloP100wayAll"])
score={}
for r in ref["phyloP100wayAll"]:
    for position in range(r["start"]+1,r["end"]+1):score[position]=float(r["value"])
science={}
# The HG19 reference-region query is frozen and verified before scratch cleanup.
science["phyloP"]=dict(url=url,file=path.name,bytes=path.stat().st_size,sha256=digest(path),items=ref["itemsReturned"],data_time=ref["dataTime"])
with tarfile.open(o.private_archive,"r:gz") as arc:
    def member(name):return load(io.TextIOWrapper(arc.extractfile("inputs/"+name),encoding="utf8"))
    oldg=member("genotypes.tsv");oldc=member("covariates.tsv");oldp=member("phenotypes.tsv")
cohorts={}
def masks(v):
    t=alleles[v];terms=t["consequence_terms"]
    flags=[]
    if "missense_variant" in terms:flags.append("missense")
    if "synonymous_variant" in terms:flags.append("synonymous")
    if "missense_variant" in terms and t.get("polyphen_prediction") in ("possibly_damaging","probably_damaging"):flags.append("polyphen_damaging_missense")
    return flags
def ann(out,vs):
    missing=[v for v in vs if int(v.split(":")[1]) not in score]
    assert not missing,missing
    emit(out/"annotations.tsv",["variant_id","conservation_phred"],([v,10*max(0,score[int(v.split(":")[1])])] for v in vs))
def sets(out,vs):
    groups=[["LDLR",m,v] for v in vs for m in masks(v)]
    emit(out/"sets.tsv",["gene","mask","variant_id"],groups)
    return {m:sum(x[1]==m for x in groups) for m in sorted({x[1] for x in groups})}
g=w/"expression";g.mkdir(exist_ok=True);vs=list(oldg[0])[1:]
assert len(vs)==9 and len(oldg)==445 and {x["id"] for x in oldg}=={x["id"] for x in oldp}
pc={x["id"]:x for x in oldp};cv={x["id"]:x for x in oldc};cov=["male","FIN","GBR","TSI","YRI"]
emit(g/"samples.tsv",["sample_id","phenotype"]+cov,([r["id"],pc[r["id"]]["pheno"]]+[cv[r["id"]][k] for k in cov] for r in oldg))
emit(g/"genotypes.tsv",["sample_id"]+vs,([r["id"]]+[r[v] for v in vs] for r in oldg))
ann(g,vs);cohorts["expression"]=dict(samples=445,variants=len(vs),sets=sets(g,vs),covariates=cov,model="quantitative LDLR expression")
g=w/"binary";g.mkdir(exist_ok=True);geno={}
with gzip.open(refs/"LDLR.b37.1kg.vcf.gz","rt") as f:
    for line in f:
        if line.startswith("##"):continue
        x=line.rstrip("\n").split("\t")
        if x[0]=="#CHROM":samples=x[9:];continue
        v=":".join([x[0],x[1],x[3],x[4]])
        if v not in alleles or not masks(v):continue
        geno[v]=[sum(map(int,gt.replace("/","|").split(":")[0].split("|"))) for gt in x[9:]]
vs=list(geno)
with (refs/"samples.panel").open() as f:population={r["sample"]:r for r in load(f)}
assert len(samples)==2504 and len(vs)==20
emit(g/"samples.tsv",["sample_id","phenotype","population"],([s,int(population[s]["gender"]=="male"),population[s]["pop"]] for s in samples))
emit(g/"genotypes.tsv",["sample_id"]+vs,([s]+[geno[v][i] for v in vs] for i,s in enumerate(samples)))
ann(g,vs);cohorts["binary"]=dict(samples=len(samples),male=sum(population[s]["gender"]=="male" for s in samples),
 variants=len(vs),sets=sets(g,vs),covariates=["population"],model="recorded sex negative control, adjusted for 1000 Genomes population")
science.update(source="Verified E-GEUV-1/1000 Genomes LDLR scientific inputs and reference panel",cohorts=cohorts,
    annotation="One positive-conservation weight per variant, ten times max(0, UCSC HG19 100-way phyloP). Values are conservation PHRED, not the P154 genome-wide ranked annotation panel.",
    prior_references=restored)
(w/"inputs.json").write_text(json.dumps(science,indent=2)+"\n")
print(cohorts)
