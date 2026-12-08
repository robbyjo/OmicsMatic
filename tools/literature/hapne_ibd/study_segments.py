"""Call hap-IBD on reference-phased Armenian haplotypes by group and chromosome arm."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time
import xml.etree.ElementTree as ET
import zipfile

SIZES={"Central":13,"Eastern":7,"Western":11,"Sasun":5}


def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def groups(path):
    with zipfile.ZipFile(path) as z:
        strings=["".join(v.itertext()) for v in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows=ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
    grp={}
    for row in rows:
        labels={}
        for cell in row.findall("{*}c"):
            s=cell.findtext("{*}v","")
            labels[re.sub(r"[0-9]+$","",cell.get("r"))]=strings[int(s)] if s and cell.get("t")=="s" else s
        if labels.get("A") in ("Central Armenians","Eastern Armenians","Western Armenians"):
            current=labels["A"].split()[0]
        if labels.get("E") in ("M","F"):
            grp[labels["A"]]="Sasun" if labels.get("B")=="Sasun" else current
    assert Counter(grp.values())==SIZES
    return grp


def vcf_gt(path):
    proc=subprocess.Popen(["bcftools","query","-f","%POS:%REF:%ALT[\t%GT]\n",str(path)],stdout=subprocess.PIPE,text=True)
    try:
        for line in proc.stdout:
            v=line.rstrip().split("\t")
            yield v[0],v[1:]
    finally:
        proc.stdout.close()
        if proc.wait():raise RuntimeError("Failed to extract measured genotypes")


def validate_phase(w):
    src=w/"target.bcf";phased=w/"phased.bcf"
    check=w/"verified-dose.json"
    if check.exists():return
    people=subprocess.check_output(["bcftools","query","-l",str(src)])
    assert people==subprocess.check_output(["bcftools","query","-l",str(phased)]) and len(people.splitlines())==36
    it=iter(vcf_gt(phased));n=0
    m,g=next(it)
    for v,d in vcf_gt(src):
        if m is not None and m==v:
            assert len(d)==len(g)==36 and all(y in ("0|0","0|1","1|0","1|1") and y.count("1")==x.count("1") for x,y in zip(d,g))
            n+=1;m,g=next(it,(None,None))
    assert m is None and n==json.loads((w/"phase.json").read_bytes())["phased_sites"]
    check.write_text(json.dumps(dict(sites=n,genotype_calls=n*36))+"\n")


def run(cmd,log):
    with log.open("w") as f:subprocess.run(list(map(str,cmd)),check=True,stdout=f,stderr=subprocess.STDOUT)


def call(arg):
    root,jar,w,region,name,ids=arg
    chrom=region["CHR"];arm=region["NAME"]
    out=root/"cohorts"/name
    vc=out/"vcf"/arm;raw=out/"calls"/arm
    rfile=out/"audit"/(arm+".json")
    if rfile.exists():return
    run(["plink2","--bcf",w/"phased.bcf","--export","vcf","bgz","id-paste=iid","--keep",out/"keep.tsv","--out",vc,
         "--chr",chrom,"--from-bp",region["FROM_BP"],"--to-bp",region["TO_BP"],"--const-fid","--threads","1","--memory","2048",
         "--maf","0.01","--snps-only","--max-alleles","2"],out/"logs"/(arm+".plink.log"))
    run(["java","-Xmx768m","-jar",jar,"gt="+str(vc)+".vcf.gz","map="+str(w/"plink.map"),"out="+str(raw),"nthreads=1"],
        out/"logs"/(arm+".caller.log"))
    bins=Counter();counts=Counter();lens=[];pairs=set()
    with gzip.open(str(raw)+".ibd.gz","rt") as source,gzip.open(out/"retained"/(arm+".ibd.gz"),"wt") as kept:
        for l in source:
            a,h,b,i,ch,lft,rgt,cm=l.rstrip().split("\t")
            assert a in ids and b in ids and a!=b and ch==str(chrom) and int(region["FROM_BP"])<=int(lft)<=int(rgt)<=int(region["TO_BP"])
            length=Decimal(cm);counts["raw"]+=1
            if length<3:continue
            kept.write(l)
            bins[int(2*length)]+=1;lens.append(float(length));pairs.add(tuple(sorted([a,b])))
            counts["exactly_3_cM"]+=length==3
    nbin=0
    with (out/"HIST"/(arm+".ibd.hist")).open("w") as f:
        for k in range(1,41):
            f.write(f"{k/200:g}\t{(k+1)/200:g}\t{bins[k]}\n");nbin+=bins[k]
    vcf=Path(str(vc)+".vcf.gz")
    with gzip.open(vcf,"rt") as inp:
        for l in inp:
            if l.startswith("#CHROM"):
                assert set(l.rstrip().split("\t")[9:])==ids
                break
        variants=sum(1 for l in inp)
    record=dict(arm=arm,group=name,people=len(ids),segregating_variants=variants,raw=counts["raw"],
                retained=len(lens),exactly_3_cM=counts["exactly_3_cM"],outside_histogram=len(lens)-nbin,
                distinct_pairs=len(pairs),maximum_cm=max(lens,default=None))
    rfile.write_text(json.dumps(record)+"\n")


def analyze(root,original_regions,workers,wait):
    jar=root/"software/hap-ibd.jar"
    assert digest(jar)=="846ddf08db5590339c58072fa9944fff8466f9c2825f9c02612cb9d38492752c"
    grp=groups(root/"mmc2.xlsx")
    with original_regions.open() as f:regs=list(csv.DictReader(f,delimiter="\t"))
    assert len(regs)==39
    for g,n in SIZES.items():
        dst=root/"cohorts"/g
        for d in ["logs","vcf","calls","audit","HIST","retained"]:(dst/d).mkdir(parents=True,exist_ok=True)
        ids=[i for i in grp if grp[i]==g]
        (dst/"keep.tsv").write_text("#IID\n"+"\n".join(ids)+"\n")
    pending=set(range(1,23));deadline=time.monotonic()+wait
    with ThreadPoolExecutor(workers) as pool:
        while pending:
            ready=[c for c in sorted(pending) if (root/f"phase{c}/phase.json").exists()]
            for c in ready:
                w=root/f"phase{c}"
                validate_phase(w)
                jobs=[(root,jar,w,r,g,{i for i in grp if grp[i]==g}) for r in regs if r["CHR"]==str(c) for g in SIZES]
                list(pool.map(call,jobs))
                pending.remove(c)
                print("Completed chromosomal calls",c,len(jobs),flush=True)
            if pending and time.monotonic()>deadline:raise TimeoutError(f"Pending chromosome calls: {sorted(pending)}")
            if pending and not ready:time.sleep(15)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("--regions",type=Path,required=True)
    p.add_argument("--workers",type=int,default=6);p.add_argument("--wait-seconds",type=int,default=14400)
    a=p.parse_args();analyze(a.root.resolve(),a.regions.resolve(),a.workers,a.wait_seconds)
