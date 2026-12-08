"""Run six genuine original mouse profiles, then compare all cell/gene values and graph edges."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

CASES=["p009-full","release-full","p009-small","release-small","p009-uniform","release-weighted-graph"]
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def save(p,j):p.write_text(json.dumps(j,indent=2)+"\n")
def read(p):
    with p.open() as f:return list(csv.reader(f,delimiter="\t"))
def direct(d,case):
    core=Path.home()/".local/opt/omicsmatic/tissue";release="p009" if case.startswith("p009") else "1.0.1"
    env=dict(os.environ,PYTHONPATH=str(core/release),OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",NUMBA_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1",MPLBACKEND="Agg")
    with (d/("seeded-"+case+".log")).open("w") as log:
        subprocess.run([core/"runtime/bin/python",d/"original_direct.py",d,case],check=True,env=env,stdout=log,stderr=subprocess.STDOUT)
def argv(d,jar,case,out):
    f=d/"tutorial-seeded"/("full" if case.endswith("full") else "small");release="p009" if case.startswith("p009") else "1.0.1"
    cmd=["java","-jar",str(jar),"tissue","original","--release",release,"--observed",str(f/"observed.tsv"),"--predicted",str(f/"predicted.tsv"),
        "--calibration-genes",str(f/"calibration.txt"),"--out",str(out)]
    if case=="release-weighted-graph":
        cmd+=["--graph",str(d/"direct-seeded"/case/"graph.tsv"),"--groups",str(d/"direct-seeded/p009-small/groups.tsv"),"--weight","spatial_connectivities"]
    else:cmd+=["--coordinates",str(f/"coordinates.tsv"),"--weight","uniform" if case=="p009-uniform" else "exp_cos"]
    if case=="p009-full":cmd+=["--k","4","--k2","1","--n-pc","15","--n-pc2","1"]
    if case=="release-full":cmd+=["--alpha",".23"]
    if case=="p009-uniform":cmd+=["--grouping","none","--mean-normalized","true"]
    if case not in ["p009-uniform","release-full"]:cmd+=["--symmetric","false"]
    if case in CASES[:4]:
        n=100 if case=="p009-full" else (10 if case=="release-full" else 7)
        cmd+=["--conditions",str(f/"conditions.tsv"),"--group1","A","--group2","B","--n-imputations",str(n)]
    return cmd
def compare(d,jar,case):
    q=d/("packaged-"+sha(jar)[:12]);q.mkdir(exist_ok=True);out=q/case
    with (q/(case+".log")).open("w") as log:subprocess.run(argv(d,jar,case,out),check=True,stdout=log,stderr=subprocess.STDOUT)
    direct=d/"direct-seeded"/case;stats={}
    for f in sorted(direct.glob("*.tsv")):
        a=read(f);b=read(out/f.name);assert len(a)==len(b)>1 and a[0]==b[0],(case,f)
        n=0;delta=0.;nonfinite=0
        for x,y in zip(a[1:],b[1:]):
            keys=2 if f.name=="graph.tsv" else 1
            assert x[:keys]==y[:keys] and len(x)==len(y)
            for xa,xb in zip(x[keys:],y[keys:]):
                if xa==xb and xa in ("NA","inf","-inf"):nonfinite+=1;continue
                v,w=float(xa),float(xb);err=abs(v-w);assert math.isfinite(err) and err<=1e-10*max(1,abs(v)),(case,f.name,err)
                n+=1;delta=max(delta,err)
        stats[f.stem]=dict(rows=len(a)-1,finite_values=n,matching_nonfinite=nonfinite,max_abs_difference=delta)
    pred=d/"tutorial-seeded"/("full" if case.endswith("full") else "small")
    lo,hi,obs=map(read,[out/"lower.tsv",out/"upper.tsv",pred/"observed.tsv"])
    ix,iy=lo[0].index("plp1"),obs[0].index("plp1");n=0;covered=0
    for x,y,z in zip(lo[1:],hi[1:],obs[1:]):
        assert x[0]==y[0]==z[0]
        if x[ix]!="NA" and y[ix]!="NA":
            n+=1;covered+=float(x[ix])<=float(z[iy])<=float(y[ix])
    return dict(tables=stats,held_out_target="plp1",finite_intervals=n,observations_covered=int(covered),observed_fraction=covered/n if n else None)
def main(d,mode,jar=None):
    if mode=="direct":
        with ThreadPoolExecutor(2) as pool:list(pool.map(lambda c:direct(d,c),CASES[:5]))
        direct(d,CASES[-1])
    else:
        jar=Path(jar)
        with ThreadPoolExecutor(2) as pool:results=dict(zip(CASES,pool.map(lambda c:compare(d,jar,c),CASES)))
        save(d/"ORIGINAL-COMPARISON.json",dict(status="PASS",species="Mus musculus",jar_sha256=sha(jar),profiles=results,
            cohort="Author osmFISH mouse cortex tutorial; 3,405 spatial, 1,000 RNA cells, 32 predicted genes, 31 10-fold calibration genes"))
if __name__=="__main__":main(Path(sys.argv[1]),*sys.argv[2:])
