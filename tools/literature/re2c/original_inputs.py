"""Select signed human BMI estimates from four GIANT age-by-sex GWAS releases and run the original author workflow."""
import csv
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import urllib.request

PIN="67d2999bbb775e6a69748788ac01b7dfa60243be"
SOURCE=Path.home()/".local/opt/omicsmatic/re2c/1.06"
NAMES=["BMI.MEN.GT50", "BMI.MEN.LE50", "BMI.WOMEN.GT50", "BMI.WOMEN.LE50"]
PARTS=["7/7d","e/ea","7/77","7/7c"]
BASE="https://giant-consortium.web.broadinstitute.org/images/"
LEADS=set("rs9939609 rs1558902 rs1421085 rs3751812 rs8050136 rs17782313 rs571312 rs6567160 rs13021737 rs10938397 rs6548238 rs7498665 rs2815752 rs7138803 rs987237".split())
def save(p,o):p.write_text(json.dumps(o,indent=2)+"\n")
def sha(p):
    with Path(p).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def grab(d,name,part):
    url=BASE+part+"/"+name+".publicrelease.txt.gz";p=d/(name+".gz")
    if not p.exists():
        q=p.with_suffix(".partial")
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Mozilla/5.0"}),timeout=90) as src,q.open("wb") as out:shutil.copyfileobj(src,out)
        q.replace(p)
    return url,p
def relevant(r):
    raw=r/"giant";raw.mkdir(exist_ok=True);cases=r/"cases";cases.mkdir(exist_ok=True)
    with ThreadPoolExecutor(4) as pool:files=list(pool.map(lambda a:grab(raw,*a),zip(NAMES,PARTS)))
    keys=set(LEADS);data=[]
    for i,(url,p) in enumerate(files):
        by={}
        with gzip.open(p,"rt") as src:
            for row in csv.DictReader(src,delimiter="\t"):
                key=row["SNP"];a,b=row["A1"].upper(),row["A2"].upper()
                if {a,b} in ({"A","T"},{"C","G"}) or len(a)!=1 or len(b)!=1:continue
                if i==0 and len(keys)<340:keys.add(key)
                if key in keys and key not in by:
                    try:
                        if float(row["se"])>0:by[key]=[a,b,row["b"],row["se"],row["N"]]
                    except ValueError:pass
        data.append(by)
    aligned=[];flips=0
    for k in sorted(set.intersection(*(set(x) for x in data))):
        parts=[k];x,y,*_=data[0][k];ok=True
        for table in data:
            a,b,beta,se,n=table[k]
            if (a,b)==(y,x):beta=str(-float(beta));flips+=1
            elif (a,b)!=(x,y):ok=False;break
            parts.extend([beta,se])
        if ok:aligned.append(parts)
    assert len(aligned)>200 and len({row[0] for row in aligned}&LEADS)>2
    def write(n,rows):(cases/n).write_text("".join("\t".join(map(str,row))+"\n" for row in rows))
    write("giant4.tsv",aligned);write("giant2.tsv",[[v[0],*v[1:3],*v[5:7]] for v in aligned]);write("giant3.tsv",[v[:7] for v in aligned])
    mask=[]
    for i,v in enumerate(aligned[:80]):
        row=v.copy()
        if i%4:row[2*(i%4)+1:2*(i%4)+3]=["NA","NA"]
        mask.append(row)
    write("missing.tsv",mask)
    for n in [2,3,4]:
        write(f"rho{n}.tsv",[[1 if i==j else 0.2 for j in range(n)] for i in range(n)])
    write("block4.tsv",[[1,.30,0,0],[.30,1,0,0],[0,0,1,.17],[0,0,.17,1]])
    save(r/"ORIGINAL-INPUTS.json",dict(status="PASS",citation="Winkler et al. 2015, DOI 10.1371/journal.pgen.1005378.",source_page="https://giant-consortium.web.broadinstitute.org/index.php/GIANT_consortium_data_files",studies=[dict(stratum=n,url=u,bytes=p.stat().st_size,sha256=sha(p)) for n,(u,p) in zip(NAMES,files)],aligned=len(aligned),predeclared_bmi_markers=len({v[0] for v in aligned}&LEADS),signed_allele_reversals=flips,selection="Prespecified named BMI loci and first non-strand-ambiguous variants in the men's >50 release until 340 unique candidates, intersection across all four public releases. Effects harmonized to first study's A1. Included same-BMI age/sex-stratified estimates for four-, three- and two-study workflows. Nonzero correlations and masked study pairs are explicitly imposed sensitivities."))
def direct(r,name,path,corr=None,nthreads=1):
    d=r/"direct"/name;d.mkdir(parents=True,exist_ok=True);prefix=d/"original"
    if not (d/"original.txt").exists():
        cmd=["bash",SOURCE/"RE2C.bash","--input",path,"--output",prefix,"--threads",str(nthreads)]
        if corr:cmd+=["--cor",corr]
        with (d/"console.log").open("wb") as f:sp.run(cmd,stdout=f,stderr=sp.STDOUT,check=True)
def cases(r):
    d=r/"cases";ex=SOURCE/"example"
    return {"published-cor":(ex/"example_input.txt",ex/"example_cor.txt",1),"published-id":(ex/"example_input.txt",None,1),"published-parallel":(ex/"example_input.txt",ex/"example_cor.txt",2),"giant4":(d/"giant4.tsv",None,2),"giant4-cor":(d/"giant4.tsv",d/"rho4.tsv",2),"giant4-block":(d/"giant4.tsv",d/"block4.tsv",2),"giant3":(d/"giant3.tsv",d/"rho3.tsv",1),"giant2":(d/"giant2.tsv",None,1)}
if __name__=="__main__":
    os.umask(0o077);r=Path(sys.argv[1]).resolve();relevant(r)
    with ThreadPoolExecutor(3) as pool:list(pool.map(lambda kv:direct(r,kv[0],*kv[1]),cases(r).items()))
