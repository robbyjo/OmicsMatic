"""Run original HPRep normalization on completed, per-chromosome P046 contact profiles."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def fit(case, study, result, script, regression, rscript):
    chrom,sample=case
    raw=study/"prepared"/chrom/sample
    case_dir=result/chrom/"fits"/sample
    case_dir.mkdir(parents=True,exist_ok=False)
    tag=sample+".5k"
    args=[str(rscript),"--vanilla",str(script),str(raw)+"/","reg_raw",tag,"5000","1","None",regression,str(case_dir)+"/"]
    with (case_dir/"original.log").open("w") as log:
        rc=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT).returncode
    norm=case_dir/(tag+".normalized.txt")
    info=case_dir/(tag+".AIC_BIC.txt")
    if rc or not norm.is_file() or not info.is_file():
        (case_dir/"FAILURE.txt").write_text("Original stage 2 could not complete; inspect original.log.\n")
        return {"physical_chromosome":chrom,"sample":sample,"original_exit":rc,"status":"failed"}
    with norm.open() as f:
        header=f.readline().split()
        assert header==["Chr","Bin1","Bin2","Obs_count","Exp_count","Normalized_count"]
        count=sum(1 for _ in f)
    with info.open() as f:
        models=list(csv.DictReader(f,delimiter="\t"))
    assert count and len(models)==2 and {i["SET"] for i in models}=={"AND","XOR"}
    destination=result/chrom/"samples"
    os.link(norm,destination/(sample+".normalized.txt"))
    os.link(result/chrom/"anchors.txt",destination/(sample+".anchors.txt"))
    return dict(physical_chromosome=chrom,sample=sample,status="passed",original_exit=0,contact_rows=count,
        normalized_sha256=digest(norm),criteria_sha256=digest(info),and_xor_fits=len(models),
        input_and_sha256=digest(raw/("reg_raw.chr1."+tag+".and")),
        input_xor_sha256=digest(raw/("reg_raw.chr1."+tag+".xor")))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--study",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--script",type=Path,required=True)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--regression",choices=["pospoisson","negbinom"],default="pospoisson")
    p.add_argument("--rscript",default="Rscript")
    opt=p.parse_args()
    assert digest(opt.script)=="46a152ee504054b28f4e83640415e4a8c49d6ce4dc435b9bda7ef5d0185b7c6a"
    roster=json.loads((opt.study/"samples.json").read_text())
    names=[item["sample"] for item in roster]
    opt.out.mkdir(parents=True,exist_ok=False)
    todo=set()
    for chrom in ["chr1","chr21"]:
        d=opt.out/chrom
        (d/"samples").mkdir(parents=True)
        with (d/"anchors.txt").open("w") as dest:
            dest.write("chr\tstart\tend\n")
            with (opt.study/"reference-inputs"/chrom/"source-anchor-bins.tsv").open() as src:
                for line in src:
                    if line.startswith("chr\t"): continue
                    dest.write(line)
        with (d/"samples.tsv").open("w") as dest:
            dest.write("sample\tnormalized\tanchors\n")
            for sample in names:
                dest.write(f"{sample}\tsamples/{sample}.normalized.txt\tsamples/{sample}.anchors.txt\n")
                todo.add((chrom,sample))
    outcomes=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=opt.workers) as pool:
        working={}
        while todo or working:
            for case in sorted(todo.copy()):
                chrom,sample=case
                if (opt.study/"prepared"/chrom/sample/"READY.json").is_file() and len(working)<opt.workers:
                    working[pool.submit(fit,case,opt.study,opt.out,opt.script,opt.regression,opt.rscript)]=case
                    todo.remove(case)
            for task in list(working):
                if task.done():
                    case=working.pop(task)
                    record=task.result()
                    outcomes.append(record)
                    print(case,record["status"],record.get("contact_rows",""),flush=True)
                    chrom=case[0]
                    here=[x for x in outcomes if x["physical_chromosome"]==chrom]
                    if len(here)==len(names):
                        (opt.out/chrom/"normalization.json").write_text(json.dumps(here,indent=2)+"\n")
            if todo or working:time.sleep(2)
    (opt.out/"normalization.json").write_text(json.dumps(outcomes,indent=2)+"\n")
