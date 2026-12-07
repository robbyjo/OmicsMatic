"""Restore and derive an independent Phase 3 GRCh38 background with one BED4 row per qualifying record."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
import requests

URL="https://ftp.ensembl.org/pub/release-115/variation/vcf/homo_sapiens/"
NAME="1000GENOMES-phase_3.vcf.gz"
CHROMS=("19","21","22")

def sha(path):
    with path.open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()

def retrieve(folder,name):
    path=folder/name
    if not path.exists():
        temp=path.with_suffix(path.suffix+".part")
        with requests.get(URL+name,stream=True,timeout=(30,180)) as resp,temp.open("wb") as f:
            resp.raise_for_status()
            for chunk in resp.iter_content(1<<20):f.write(chunk)
            if resp.headers.get("content-length") and f.tell()!=int(resp.headers["content-length"]):raise ValueError("Incomplete VCF download")
        temp.replace(path)
    return path

def render(vcf,chromosomes,target):
    tmp=target.with_suffix(".part.bed")
    query=["bcftools","query","--regions",",".join(chromosomes),"--include","TYPE=\"snp\" && N_ALT=1 && INFO/EUR>=0.01 && INFO/EUR<=0.99","--format","%CHROM\t%POS\t%ID\t%REF\t%ALT\n",str(vcf)]
    counts={}
    with subprocess.Popen(query,stdout=subprocess.PIPE,text=True) as proc,tmp.open("w") as f:
        for ln in proc.stdout:
            ch,pos,snp,ref,alt=ln.rstrip().split("\t")
            if len(ref)!=1 or len(alt)!=1 or not re.fullmatch(r"rs\d+",snp):continue
            f.write(f"chr{ch}\t{int(pos)-1}\t{pos}\t{snp}\n")
            counts[ch]=counts.get(ch,0)+1
        if proc.wait():raise RuntimeError("bcftools query failed")
    if set(counts)!=set(chromosomes):raise ValueError("One or more empty requested chromosomes")
    tmp.replace(target)
    return dict(path=target.name,counts=counts,bytes=target.stat().st_size,sha256=sha(target))

def main(root):
    downloads=root/"downloads";inputs=root/"inputs"
    downloads.mkdir(exist_ok=True);inputs.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as e:vcf,index,checks=list(e.map(lambda n:retrieve(downloads,n),(NAME,NAME+".csi","CHECKSUMS")))
    expected={t[2]:t[:2] for t in (line.split() for line in checks.read_text().splitlines()) if len(t)>=3}
    files=[]
    for p in (vcf,index):
        legacy=subprocess.check_output(["sum","-r",str(p)],text=True).split()[:2]
        if list(map(int,legacy))!=list(map(int,expected[p.name])):raise ValueError("Upstream checksum failed")
        files.append(dict(name=p.name,source=URL+p.name,bytes=p.stat().st_size,sha256=sha(p),upstream_sum_r=legacy))
    outputs=[]
    with ThreadPoolExecutor(max_workers=3) as e:
        outputs.extend(e.map(lambda c:render(vcf,[c],inputs/("background.chr"+c+".bed")),CHROMS))
    joined=inputs/"background.regional.bed"
    with joined.open("wb") as out:
        for c in CHROMS:
            with (inputs/("background.chr"+c+".bed")).open("rb") as f:
                import shutil
                shutil.copyfileobj(f,out)
    outputs.append(dict(path=joined.name,counts={k:v for r in outputs for k,v in r["counts"].items()},bytes=joined.stat().st_size,sha256=sha(joined)))
    record=dict(source_files=files,source_checklist=URL+"CHECKSUMS",rule="GRCh38 autosomal biallelic A/C/G/T SNP records with an rs identifier and European Phase 3 allele frequency in [0.01,0.99]; first three BED fields are chromosome, POS-1, POS.",slices=outputs)
    (root/"background-regional.json").write_text(json.dumps(record,indent=2)+"\n")
    if args.all_autosomes:
        outputs.append(render(vcf,[str(c) for c in range(1,23)],inputs/"background.autosomal.bed"))
        (root/"background-all.json").write_text(json.dumps(record,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--all-autosomes",action="store_true");args=p.parse_args();main(args.root)
