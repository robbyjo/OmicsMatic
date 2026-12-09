#!/usr/bin/env python3
"""Compare independent original and Java random meioses at the family level, retaining discrepancies."""
import argparse
import bisect
import collections
import csv
import hashlib
import json
import math
import re
import statistics
import subprocess
from pathlib import Path

from original_references import DIGESTS

N = 512
ORIGINAL_SEED = "3075670188"
NATIVE_SEED = "127831"
ALPHA = 0.001
METRICS = ("segments_ibd1", "segments_ibd2", "cm_ibd1", "cm_ibd2")
MODELS = ("poisson","interference")


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def endpoints(path):
    corners = {}
    with path.open() as handle:
        for row in handle:
            if row.startswith("#"):continue
            chrom,bp,male,female = row.split()
            xy=(int(bp), (float(male)+float(female))/2.0)
            if chrom not in corners:corners[chrom]=[xy,xy]
            corners[chrom][1]=xy
    if len(corners)!=22:raise ValueError("Expected 22 human autosomes")
    return corners


def type_flags(mode, references, upstream):
    if mode=="poisson":return ["--pois" if upstream else "--poisson"]
    return ["--intf" if upstream else "--interference",str(references/"nu_p_campbell.tsv")]


def prepare(args, work, references):
    work.mkdir()
    (work/"family.def").write_text(f"def nuclear {N} 2\n1 1 1\n2 2 1\n")
    (work/"family.tsv").write_text("id\tfather\tmother\nfather\t0\t0\nmother\t0\t0\n"
                                  "sib1\tfather\tmother\nsib2\tfather\tmother\n")
    (work/"pairs.tsv").write_text("id1\tid2\nfather\tsib1\nfather\tsib2\nmother\tsib1\nmother\tsib2\nsib1\tsib2\n")
    for mode in MODELS:
        path=work/("source-"+mode)
        path.mkdir()
        cmd=[str(args.original.resolve()),"-d",str(work/"family.def"),"-m",str(references/"refined_mf.simmap"),
             *type_flags(mode,references,True),"--seed",ORIGINAL_SEED,"--fam","-o","simulation"]
        with (path/"screen.log").open("wb") as log:
            subprocess.run(cmd,cwd=path,stdout=log,stderr=subprocess.STDOUT,check=True)


def parent_record(seen, identity, chrom, start, end, state, start_cm, end_cm, length_cm, bounds):
    if identity in seen:raise ValueError("Duplicated parent/offspring chromosome")
    first,last=bounds[chrom]
    if (int(start)!=first[0] or int(end)!=last[0] or state!="IBD1"
            or abs(float(start_cm)-first[1])>0.00005 or abs(float(end_cm)-last[1])>0.00005
            or abs(float(length_cm)-(last[1]-first[1]))>0.00005):
        raise ValueError("Parent/offspring chromosome did not span the entire human map: "+repr(identity))
    seen.add(identity)


def collect(path, original, bounds):
    values={n:[0,0,0.0,0.0] for n in range(1,N+1)}
    parents=set()
    if original:
        family=[s.split() for s in (path/"simulation-everyone.fam").read_text().splitlines()]
        children={f[1]:set(f[2:4]) for f in family if f[2]!="0" and f[3]!="0"}
        if len(children)!=N*2:raise ValueError("Incomplete original pedigree ensemble")
        with (path/"simulation.seg").open() as source:
            for row in source:
                a,b,chrom,start,end,state,l,r,d=row.split()
                n=int(re.match(r"nuclear([0-9]+)_",a).group(1))
                if a in children.get(b,set()) or b in children.get(a,set()):
                    parent_record(parents,(n,a,b,chrom),chrom,start,end,state,l,r,d,bounds)
                else:
                    if a not in children or children[a]!=children.get(b) or state not in ("IBD1","IBD2"):
                        raise ValueError("Unexpected relationship or state in original ensemble")
                    i=int(state[-1])-1
                    values[n][i]+=1
                    values[n][i+2]+=float(d)
    else:
        with (path/"truth.tsv").open() as source:
            for row in csv.DictReader(source,delimiter="\t"):
                n=int(row["replicate"]);a,b=row["id1"],row["id2"];chrom=row["chromosome"]
                if a in ("father","mother"):
                    parent_record(parents,(n,a,b,chrom),chrom,row["start_bp"],row["end_bp"],row["state"],
                                  row["start_cm"],row["end_cm"],row["length_cm"],bounds)
                else:
                    if (a,b)!=("sib1","sib2") or row["state"] not in ("IBD1","IBD2"):
                        raise ValueError("Unexpected relationship or state in native ensemble")
                    i=int(row["state"][-1])-1
                    values[n][i]+=1
                    values[n][i+2]+=float(row["length_cm"])
        sibs=0
        with (path/"pair-summary.tsv").open() as summary:
            for row in csv.DictReader(summary,delimiter="\t"):
                if (row["id1"],row["id2"])==("sib1","sib2"):
                    observed=values[int(row["replicate"])]
                    if any(abs(float(row[k])-observed[i])>0.0001 for i,k in enumerate(METRICS)):
                        raise ValueError("Native segment and pedigree summary totals disagree")
                    sibs+=1
        if sibs!=N:raise ValueError("Missing native sibling summary")
    if len(parents)!=N*4*len(bounds):raise ValueError("Incorrect number of parent/offspring chromosomes")
    return list(values.values()),len(parents)


def evaluate(left,right):
    x=sorted(left);y=sorted(right)
    mx=statistics.mean(x);my=statistics.mean(y)
    se=math.sqrt(statistics.variance(x)/N+statistics.variance(y)/N)
    d=max(abs(bisect.bisect_right(x,v)-bisect.bisect_right(y,v))/N for v in set(x+y))
    limit=math.sqrt(-0.5*math.log(ALPHA/(2*8))*(2/N))
    z=abs(mx-my)/se if se else 0 if mx==my else math.inf
    return dict(original_mean=mx,native_mean=my,mean_difference=my-mx,pooled_standard_error=se,
                standardized_mean_difference=z,ks_distance=d,ks_limit=limit,
                mean_check_pass=z<=5,distribution_check_pass=d<=limit)


def run(args):
    work=args.work.resolve();ref=args.references.resolve()
    for name in ("refined_mf.simmap","nu_p_campbell.tsv"):
        if sha(ref/name)!=DIGESTS[name]:raise ValueError("Human reference hash mismatch: "+name)
    if args.phase=="direct":
        prepare(args,work,ref)
        return
    if not args.jar or not args.receipt or sha(args.jar)!=args.jar_sha256:
        raise ValueError("Supply the verified JAR, its digest and a new receipt")
    bounds=endpoints(ref/"refined_mf.simmap")
    results={}
    for mode in MODELS:
        native=work/("native-"+mode)
        cmd=[args.java,"-Xmx2g","-jar",str(args.jar.resolve()),"ped-sim","simulate",
             "--pedigree",str(work/"family.tsv"),"--pairs",str(work/"pairs.tsv"),"--map",str(ref/"refined_mf.simmap"),
             *type_flags(mode,ref,False),"--replicates",str(N),"--seed",NATIVE_SEED,"--out",str(native)]
        subprocess.run(cmd,check=True)
        direct=work/("source-"+mode)
        x,np=collect(direct,True,bounds);y,nq=collect(native,False,bounds)
        metrics={name:evaluate([r[i] for r in x],[r[i] for r in y]) for i,name in enumerate(METRICS)}
        results[mode]=dict(original_qualified_parent_offspring_chromosomes=np,native_qualified_parent_offspring_chromosomes=nq,
                           original_seg_sha256=sha(direct/"simulation.seg"),native_truth_sha256=sha(native/"truth.tsv"),
                           family_metrics=metrics)
    passed=all(v["mean_check_pass"] and v["distribution_check_pass"]
               for r in results.values() for v in r["family_metrics"].values())
    result=dict(status="PASS" if passed else "DISTRIBUTION_DIFFERENCE",families_per_implementation_per_model=N,
                independent_pedigree="unrelated founders, two children",original_version="1.4",
                original_executable_sha256=sha(args.original),jar_sha256=args.jar_sha256,
                original_seed=ORIGINAL_SEED,native_seed=NATIVE_SEED,
                prespecified_mean_limit_pooled_standard_errors=5,ks_familywise_alpha=ALPHA,bonferroni_tests=8,
                parent_offspring_endpoint_tolerance_cm=0.00005,results=results)
    with args.receipt.open("x") as handle:json.dump(result,handle,indent=2,allow_nan=False);handle.write("\n")
    if not passed:raise SystemExit(2)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","verify"])
    for key in ("references","work","original"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--jar",type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--receipt",type=Path)
    p.add_argument("--java",default="java")
    run(p.parse_args())
