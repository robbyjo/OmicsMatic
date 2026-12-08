"""Compare genuine upstream reconstructions with all packaged mouse analysis modes."""
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from original_references import sha,save

CASES=[(release,pv,size,mode) for release,pv in [("upstream",30),("p009",15)] for size in ["full","small"] for mode in ["predict","leave-one-out"]]
PUBLISHED={"Lamp5":0.412915,"Kcnip2":0.419512,"Rorb":0.497496,"Tbr1":0.543648,"Syt6":0.379520}
def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def case_name(parameters):
    return "-".join(str(i) for i in parameters)
def args(d,jar,opt,out):
    release,pv,size,mode=opt;f=d/"tutorial";prefix="small-" if size=="small" else ""
    return ["java","-jar",str(jar),"spage","original","--release",release,"--n-pv",str(pv),"--cores","1","--seed","0",
        "--mode",mode,"--spatial",str(f/(prefix+"spatial.tsv.gz")),"--reference",str(f/(prefix+"reference.tsv.gz")),
        "--genes",str(f/("novel.txt" if mode=="predict" else "held.txt")),"--out",str(out)]
def run_direct(d,opt):
    name=case_name(opt);env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    (d/"direct").mkdir(exist_ok=True)
    with (d/"direct"/(name+".log")).open("w") as log:
        subprocess.run([Path.home()/".local/opt/omicsmatic/spage/runtime/bin/python",d/"original_direct.py",d,*map(str,opt)],
                       env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
def compare(d,jar,opt,qual):
    name=case_name(opt);out=qual/name
    if not out.is_dir():
        with (qual/(name+".log")).open("w") as log:subprocess.run(args(d,jar,opt,out),stdout=log,stderr=subprocess.STDOUT,check=True)
    a=table(d/"direct"/name/"predictions.tsv");b=table(out/"predictions.tsv")
    assert len(a)==len(b)>0 and list(a[0])==list(b[0])
    genes=list(a[0])[1:];maximum=0
    for raw,pkg in zip(a,b):
        assert raw["cell_id"]==pkg["cell_id"]
        for g in genes:
            delta=abs(float(raw[g])-float(pkg[g]));assert delta<1e-11,(name,g,delta);maximum=max(maximum,delta)
    summaries=table(out/"run-summary.tsv");diag=table(out/"diagnostics.tsv")
    assert all(r["status"]=="supported" for r in diag)
    result=dict(release=opt[0],requested_pv=opt[1],scale=opt[2],mode=opt[3],spatial_cells=len(a),
        targets=len(genes),expression_values=len(a)*len(genes),maximum_absolute_difference=maximum,
        retained_pvs=[int(r["retained_pv"]) for r in summaries],neighbor_support_rows=len(diag))
    if opt[3]=="leave-one-out":
        da=table(d/"direct"/name/"metrics.tsv");db=table(out/"metrics.tsv");assert len(da)==len(db)==len(genes)
        for x,y in zip(da,db):assert x["gene"]==y["gene"] and x["n"]==y["n"] and abs(float(x["spearman"])-float(y["spearman"]))<1e-12
        result["spearman"]={r["gene"]:float(r["spearman"]) for r in db}
        if opt[:3]==("upstream",30,"full"):
            result["published_tutorial_printed_spearman"]=PUBLISHED
            result["difference_from_printed"]={k:result["spearman"][k]-v for k,v in PUBLISHED.items()}
    return name,result
def main(d,action,jar=None):
    if action=="direct":
        with ThreadPoolExecutor(3) as pool:list(pool.map(lambda opt:run_direct(d,opt),CASES))
    else:
        jar=Path(jar);out=d/("packaged-"+sha(jar)[:12]);out.mkdir(exist_ok=True)
        with ThreadPoolExecutor(3) as pool:profiles=dict(pool.map(lambda opt:compare(d,jar,opt,out),CASES))
        save(d/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=sha(jar),species="Mus musculus",
            data_doi="10.5281/zenodo.3967291",profiles=profiles,total_expression_values=sum(r["expression_values"] for r in profiles.values())))
if __name__=="__main__":main(Path(sys.argv[1]),*sys.argv[2:])
