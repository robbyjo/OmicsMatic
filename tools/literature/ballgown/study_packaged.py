"""Compare the packaged routes to the two original Ballgown releases and all six archived reference-RNA tables."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

from study_historical import compare, number, table

MEASURES={"gene":["FPKM"],"transcript":["FPKM","cov"],"exon":["rcount","ucount","mrcount","cov","cov_sd","mcov","mcov_sd"],"intron":["rcount","ucount","mrcount"]}

def matrix(a,b):
    def read(path):
        with path.open() as f:
            reader=csv.reader(f,delimiter="\t");header=next(reader);rows={}
            for row in reader:
                if len(row)!=len(header) or row[0] in rows:raise ValueError("Invalid result row")
                rows[row[0]]=row[1:]
            return header,rows
    ah,ar=read(a);bh,br=read(b)
    if ah!=bh or ar.keys()!=br.keys():raise ValueError("Sample or feature identity differs")
    worst=0.;absdiff=0.;bad=equal=0
    for k,row in ar.items():
        for x,y in zip(row,br[k]):
            u,v=number(x),number(y)
            if math.isfinite(u)!=math.isfinite(v):bad+=1
            if math.isfinite(u) and math.isfinite(v):
                d=abs(u-v);absdiff=max(absdiff,d);worst=max(worst,d/max(1,abs(u),abs(v)));equal+=u==v
            elif not math.isfinite(u) and not math.isfinite(v):equal+=1
    return dict(features=len(ar),samples=len(ah)-1,cells=len(ar)*(len(ah)-1),ordered_ids_identical=list(ar)==list(br),
                missing_disagreements=bad,identical_values=equal,max_absolute_difference=absdiff,max_scaled_difference=worst)

def agrees(x):
    return (x["reference_only"]==x["observed_only"]==x["nominal_decision_mismatches"]==x["fdr_decision_mismatches"]==0 and
            all(z["missing_disagreements"]==0 and z["max_scaled_difference"]<=1e-10 for z in x["statistics"].values()))

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","direct236","direct246","lib236","lib246","reported","work","out"):
        cli.add_argument("--"+n,type=Path,required=True)
    cli.add_argument("--workers",type=int,default=2);cli.add_argument("--unfiltered-only",action="store_true")
    args=cli.parse_args();args.work.mkdir(exist_ok=False)
    spec=[];editions={"2.36.0":(args.direct236,args.lib236),"2.46.0":(args.direct246,args.lib246)}
    samples=str((args.direct236/"samples.tsv").resolve());pheno=str((args.direct236/"phenotypes.tsv").resolve())
    for feat,values in MEASURES.items():
        for measure in values:
            spec.append(("native-"+feat+"-"+measure,["expression","--feature",feat,"--measure",measure],("native",feat,measure)))
    for version,(_,lib) in editions.items():
        opts=["--version",version,"--r-library",str(lib.resolve())]
        for feat in ["gene","transcript"]:
            spec.append((version+"-"+feat+"-expr",["expression-original","--feature",feat,"--measure","FPKM"]+opts,("original",feat,version)))
            for filtered in ([False] if args.unfiltered_only else [False,True]):
                stat=["stattest-original","--feature",feat,"--measure","FPKM","--phenotypes",pheno,"--covariate","type","--type","categorical","--reference","HBR","--fold-change","true"]
                if filtered:stat+=["--min-transcript-fpkm-variance","1"]
                spec.append((version+"-"+feat+("-filtered" if filtered else "-full"),stat+opts,("test",feat,version,filtered)))
    def run(s):
        name,flags,kind=s;dest=args.work/name
        cmd=["java","-jar",str(args.jar.resolve()),"ballgown"]+flags+["--samples",samples,"--out",str(dest.resolve())]
        with (args.work/(name+".log")).open("x") as f:
            proc=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})
        if proc.returncode:return name,dict(pass_case=False,exit_code=proc.returncode)
        mode,feat,key=kind[:3]
        if mode=="native":
            res={v:matrix(d/(feat+"-"+key+".tsv"),dest/"expression.tsv") for v,(d,_) in editions.items()}
            ok=all(x["missing_disagreements"]==0 and x["max_scaled_difference"]<=1e-10 for x in res.values())
        elif mode=="original":
            res=matrix(editions[key][0]/(feat+"-FPKM.tsv"),dest/"expression.tsv")
            ok=res["missing_disagreements"]==0 and res["max_scaled_difference"]<=1e-10
        else:
            suffix="_filtered" if kind[-1] else ""
            file=f"UHR_vs_HBR_{feat}_results{suffix}.tsv"
            actual=table(dest/"stattest.tsv")
            res=dict(against_direct=compare(table(editions[key][0]/file),actual),against_archived=compare(table(args.reported/file),actual))
            if kind[-1]:
                nominal={k:v for k,v in actual.items() if number(v["pval"])<.05}
                res["against_archived_nominal"]=compare(table(args.reported/f"UHR_vs_HBR_{feat}_results_sig.tsv"),nominal)
            ok=all(agrees(x) for x in res.values())
        return name,dict(pass_case=ok,exit_code=0,comparisons=res)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        results=dict(pool.map(run,spec))
    passed=all(x["pass_case"] for x in results.values())
    data=dict(status="PASS" if passed else "FAIL",scope="Griffith pooled reference-RNA ctab and saved stattest outputs. Independent of P223 clinical results.",
              jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),native_expression_cases=13,
              original_expression_cases=4,original_model_cases=4 if args.unfiltered_only else 8,
              measured_samples=6,full_historical_grid=not args.unfiltered_only,results=results)
    with args.out.open("x") as f:json.dump(data,f,indent=2);f.write("\n")
    if not passed:raise SystemExit("Measured comparison failed; see result and command logs.")
if __name__=="__main__":main()
