"""Run original single-trait CAVIAR with released signed LD/Z inputs and controlled transformations."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import resource
import subprocess

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
BASE={
 "ddb1":("2.0","DDB1*.ZScores","DDB1*.ld"),
 "igap":("2.2","GWAS.MC*.txt","GWAS.ADGC*.ld"),
 "cardiogenics":("2.2","eQTL*.Z.txt","eQTL*.LD.ld")}
PLANS={
 "ddb1-one":("ddb1",1,.95,.01,True),"ddb1-two":("ddb1",2,.95,.01,True),
 "ddb1-no-hist":("ddb1",1,.8,.1,False),
 "igap-one":("igap",1,.95,.01,True),"igap-two":("igap",2,.95,.01,True),
 "qtl-one":("cardiogenics",1,.95,.01,True),"qtl-two":("cardiogenics",2,.95,.01,True),
 "qtl-three-prior":("cardiogenics-first20",3,.8,.1,True),
 "qtl-three-prior-inverted":("cardiogenics-first20-inverted",3,.8,.1,True),
 "qtl-perfect":("cardiogenics-perfect",1,.95,.01,True)}
LEGACY=("ddb1-one","igap-one","qtl-one")
def inputs(root):
    for label,(v,z,l) in BASE.items():
        src=next((root/"src"/v).glob("*/CAVIAR-C++/sample_data"));dest=root/"inputs"/label;dest.mkdir(parents=True,exist_ok=True)
        for n,pattern in [("z.tsv",z),("ld.txt",l)]:shutil.copyfile(next(src.glob(pattern)),dest/n)
    source=root/"inputs/cardiogenics"
    z=[row.split() for row in (source/"z.tsv").read_text().splitlines()]
    m=[list(map(float,row.split())) for row in (source/"ld.txt").read_text().splitlines()]
    if len({s for s,_ in z})!=len(z) or any(len(r)!=len(z) for r in m):raise ValueError("Source axis mismatch")
    perfect=next((i,j) for i in range(len(z)) for j in range(i) if abs(m[i][j])==1)
    for label,ix,rev in [("cardiogenics-first20",list(range(20)),False),("cardiogenics-first20-inverted",list(reversed(range(20))),True),
                          ("cardiogenics-perfect",list(perfect),False)]:
        d=root/"inputs"/label;d.mkdir(exist_ok=True)
        sgn=lambda i:-1 if rev and i%5==0 else 1
        (d/"z.tsv").write_text("".join(z[i][0]+"\t"+format(sgn(i)*float(z[i][1]),".17g")+"\n" for i in ix))
        (d/"ld.txt").write_text("".join(" ".join(format(sgn(i)*sgn(j)*m[i][j],".17g") for j in ix)+"\n" for i in ix))
    products={}
    for d in sorted((root/"inputs").iterdir()):
        ids=[row.split()[0] for row in (d/"z.tsv").read_text().splitlines()]
        (d/"axis.tsv").write_text("variant_id\n"+"\n".join(ids)+"\n")
        ld=d/"ld.txt";z=d/"z.tsv"
        mat=[list(map(float,n.split())) for n in ld.read_text().splitlines()]
        stat=[float(n.split()[1]) for n in z.read_text().splitlines()]
        products[d.name]=dict(variants=len(ids),signed_Z=[min(stat),max(stat)],perfect_off_diagonal_pairs=sum(abs(mat[i][j])==1 for i in range(len(ids)) for j in range(i)),
                                     ld_sha256=sha(ld),z_sha256=sha(z))
    return products
def profiles():
    return [(v,n) for v in ("2.0","2.2","1.0") for n in (LEGACY if v=="1.0" else PLANS.keys())]
def execute(job,root,prefix,run_dir):
    v,name=job;sample,k,rho,gamma,hist=PLANS[name];d=root/"inputs"/sample;o=root/run_dir/v/name
    if o.exists():raise ValueError("Refusing to append to a previous direct CAVIAR result: "+str(o))
    o.mkdir(parents=True)
    bin=prefix/v/"bin/CAVIAR"
    cmd=[str(bin),"-l",str(d/"ld.txt"),"-z",str(d/"z.tsv"),"-o",str(o/"model"),"-c",str(k),"-r",str(rho),"-g",str(gamma)]
    if hist:cmd+=["-f","1"]
    with (o/"console.txt").open("w") as f:
        r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=300,
            env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"))
    if r.returncode:
        console=(o/"console.txt").read_text()
        if (v,name)!=("2.0","igap-two") or "inverse of singular matrix" not in console:raise ValueError("Unexpected source failure "+str(job))
        return dict(release=v,name=name,input=sample,variants=75,max_causal=k,rho=rho,gamma=gamma,histogram_enabled=hist,
            status="unreportable_original_error",return_code=r.returncode,reason="Armadillo singular inverse",partial_output_files=sorted(p.name for p in o.glob("model*")))
    post=[x.split() for x in (o/"model_post").read_text().splitlines()]
    header=post[0][0]=="SNP_ID"
    if header:post=post[1:]
    ids=[x.split()[0] for x in (d/"z.tsv").read_text().splitlines()]
    if [p[0] for p in post]!=ids:raise ValueError("Posterior axis mismatch")
    p=[float(x[2]) for x in post];w=[float(x[1]) for x in post]
    if not all(math.isfinite(x) and 0<=x<=1 for x in p+w):raise ValueError("Undefined source posterior")
    cs=(o/"model_set").read_text().splitlines()
    counts=[float(x) for x in (o/"model_hist").read_text().split()] if hist else []
    status="reportable"
    if hist and (len(counts)!=k+1 or abs(sum(counts)-1)>2e-5):
        if (v,name)!=("2.2","igap-two"):raise ValueError("Unexpected original histogram discrepancy")
        status="unreportable_original_histogram"

    if not hist and (o/"model_hist").exists():raise ValueError("Unexpected histogram")
    if len(cs)!=len(set(cs)) or not set(cs)<=set(ids) or abs(sum(w)-1)>2e-5:raise ValueError("Source output mismatch")
    return dict(status=status,release=v,name=name,input=sample,variants=len(p),max_causal=k,rho=rho,gamma=gamma,histogram_enabled=hist,
            output_header=header,credible_set_size=len(cs),top_id=ids[p.index(max(p))],top_pip=max(p),sum_pip=sum(p),sum_mass=sum(w),
            histogram=counts,likelihood=float((o/"model.log").read_text().strip()) if (o/"model.log").exists() else None)
def main(root,prefix,out,run_dir):
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    data=inputs(root)
    with ThreadPoolExecutor(3) as exec:res=list(exec.map(lambda j:execute(j,root,prefix,run_dir),profiles()))
    out.write_text(json.dumps(dict(status="PASS",inputs=data,results=res),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/caviar");p.add_argument("--run-dir",default="direct-final");a=p.parse_args()
    main(a.root.resolve(),a.prefix.expanduser(),a.out,a.run_dir)
