"""Acquire the public, build-matched sources used by the LDLR genotype/GEUVADIS expression comparison."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

EXPRESSION = "https://zenodo.org/records/15596289/files/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz?download=1"
VCF = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr19.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
VEP = "https://grch37.rest.ensembl.org/vep/human/region?canonical=1"
REGION = "19:11200038-11244492"


def candidates(root):
    with gzip.open(root/"expression.gz","rt") as stream:
        expression=set(stream.readline().split()[4:])
    with (root/"samples.panel").open() as stream:
        population={r["sample"] for r in csv.DictReader(stream,delimiter="\t")}
    requests=[]
    with gzip.open(root/"LDLR.b37.1kg.vcf.gz","rt") as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            x=line.rstrip("\n").split("\t")
            if x[0]=="#CHROM":
                keep=[j for j,s in enumerate(x[9:]) if s in expression and s in population]
                continue
            gt=[x[j+9].split(":")[0].replace("|","/").split("/") for j in keep]
            if any("." in row for row in gt):
                continue
            mac=sum(sum(map(int,row)) for row in gt)
            if 0<mac/(2*len(gt))<=0.05:
                requests.append(" ".join([x[0],x[1],x[1],x[3]+"/"+x[4],"1"]))
    return {"variants":requests}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--bcftools",default="bcftools")
    args=p.parse_args()
    root=args.out.resolve()
    root.mkdir(parents=True,exist_ok=False)
    for name,url in [("expression.gz",EXPRESSION),("samples.panel",PANEL)]:
        subprocess.run(["curl","-fLsS","--retry","2","-o",str(root/name),url],check=True)
    with (root/"expression.gz").open("rb") as f:
        assert hashlib.file_digest(f,"md5").hexdigest()=="500bffeed8e0f770c157e0189e9e50ae"
    path=root/"LDLR.b37.1kg.vcf.gz"
    subprocess.run([args.bcftools,"view","--no-version","-r",REGION,"--types","snps","-m2","-M2","-Oz","-o",str(path),VCF],cwd=root,check=True)
    subprocess.run([args.bcftools,"index","-t",str(path)],check=True)
    annotate(root)


def annotate(root):
    query=candidates(root)
    (root/"vep-full-request.json").write_text(json.dumps(query),encoding="utf-8")
    results=[]
    for start in range(0,len(query["variants"]),150):
        batch=query["variants"][start:start+150]
        request=urllib.request.Request(VEP,data=json.dumps({"variants":batch}).encode(),
                                       headers={"Content-Type":"application/json","Accept":"application/json"})
        with urllib.request.urlopen(request,timeout=120) as stream:
            data=json.load(stream)
        if len(data)!=len(batch):
            raise ValueError("Incomplete GRCh37 Ensembl VEP response")
        results.extend(data)
    (root/"vep-full-ldlr.json").write_text(json.dumps(results,separators=(",",":")),encoding="utf-8")


if __name__=="__main__":
    main()
