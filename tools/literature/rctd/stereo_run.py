"""Run three original and packaged P117 first-stage RCTD comparisons serially at low priority."""
import argparse
import csv
import datetime as dt
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

DONORS=("female20","male13","male40")
PARENTS=("AdrenoMesen","Medulla","Endothelium","Immune")
TOLERANCE=1e-8


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def records(path):
    with path.open() as f:
        r=csv.DictReader(f,delimiter="\t")
        rows=list(r)
    if not rows or len({x["spot_id"] for x in rows})!=len(rows):
        raise ValueError("Missing or duplicate spot identifiers in "+str(path))
    return r.fieldnames,rows


def measure(direct,packaged,name):
    ah,rows=records(direct/name)
    bh,other=records(packaged/name)
    if ah!=bh or [x["spot_id"] for x in rows]!=[x["spot_id"] for x in other]:
        raise ValueError("Native and packaged axes differ in "+name)
    numeric=set(ah)-{"spot_id"} if name!="classifications.tsv" else {"min_score","singlet_score"}
    categorical=set(ah)-numeric-{"spot_id"}
    maximum=0.; different_categories=0; unequal_numeric=0
    for left,right in zip(rows,other):
        different_categories+=sum(left[k]!=right[k] for k in categorical)
        for k in numeric:
            x,y=left[k],right[k]
            if x==y: continue
            if x in {"NA","NaN"} or y in {"NA","NaN"}: raise ValueError("Numeric missingness differs")
            d=abs(float(x)-float(y))
            if not math.isfinite(d): raise ValueError("Nonfinite numeric discrepancy")
            maximum=max(d,maximum);unequal_numeric+=int(d>0)
    return dict(rows=len(rows),data_columns=len(ah)-1,order_and_ids_identical=True,categorical_discrepancies=different_categories,
                unequal_numeric_values=unequal_numeric,max_numeric_absolute_difference=maximum,
                same_bytes=sha(direct/name)==sha(packaged/name),pass_tolerance=maximum<=TOLERANCE and not different_categories)


def match_labels(work,key,results):
    _,published=records(work/"inputs"/key/"spots.tsv")
    _,classes=records(results/"classifications.tsv")
    by_id={x["spot_id"]:x for x in published}
    if len(published)!=250 or not {x["spot_id"] for x in classes}<=set(by_id):
        raise ValueError("Unexpected spatial fit membership")
    counts={}
    table={p:{c:0 for c in PARENTS} for p in PARENTS}
    missing=0
    for row in classes:
        spot=row["spot_id"]; cls=row["spot_class"]
        counts[cls]=counts.get(cls,0)+1
        if cls!="singlet": continue
        expected=by_id[spot]["published_parent"]
        if not expected: missing+=1; continue
        table[expected][row["first_type"]]+=1
    denominator=sum(sum(r.values()) for r in table.values()); same=sum(table[k][k] for k in PARENTS)
    return dict(selected=len(published),fitted=len(classes),not_fitted=len(published)-len(classes),original_classes=counts,
                missing_published_parent_among_singlets=missing,comparable_singlets=denominator,
                matched_published_parent=same,agreement=same/denominator if denominator else None,
                confusion_rows_published_columns_first_stage=table)


def compare(work,key):
    direct=work/(key+"-direct"); packaged=work/(key+"-packaged")/"results"
    if not (direct/"fitted.rds").is_file() or not (packaged/"fitted.rds").is_file():
        raise ValueError("A fitted object is missing")
    comp={name:measure(direct,packaged,name) for name in ("weights.tsv","two-type-weights.tsv","classifications.tsv")}
    direct_labels=match_labels(work,key,direct)
    packaged_labels=match_labels(work,key,packaged)
    _,statuses=records(packaged/"spot-status.tsv")
    if len(statuses)!=250 or direct_labels["selected"]!=250: raise ValueError("Selection census differs")
    return dict(tables=comp,within_prespecified_tolerance=all(x["pass_tolerance"] for x in comp.values()),
                original_vs_published=direct_labels,packaged_vs_published=packaged_labels,
                original_fitted_sha256=sha(direct/"fitted.rds"),packaged_fitted_sha256=sha(packaged/"fitted.rds"))


def run(args,work,key,phase,env):
    log=work/(key+"-"+phase+".log")
    receipt=work/(key+"-"+phase+".execution.json")
    if phase=="direct":
        cmd=[args.rscript,"--vanilla",work/"stereo_fit.R","direct",work,args.reference,key]
    else:
        cmd=["java","-Xmx1g","-jar",args.jar,"rctd","--mode","doublet","--seed","117","--cores","1",
             "--rscript",args.rscript,"--spatial-rds",work/"objects"/(key+".rds"),"--reference-rds",work/"objects/Reference.rds",
             "--out",work/(key+"-packaged")]
    cmd=list(map(str,cmd))
    if receipt.exists():
        prior=load(receipt)
        if prior["command"]!=cmd or prior["jar_sha256"]!=args.jar_sha256:
            raise ValueError("Existing receipt is from a different command")
        return prior["exit_code"]
    if log.exists() or (work/(key+"-"+phase)).exists():
        raise ValueError("A pending or partial fit exists; inspect it before rerunning "+key+" "+phase)
    start=dt.datetime.now(dt.timezone.utc).isoformat()
    with log.open("x") as f:
        status=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env,cwd=work).returncode
    record=dict(command=cmd,started=start,finished=dt.datetime.now(dt.timezone.utc).isoformat(),exit_code=status,jar_sha256=args.jar_sha256,
                threads=1,nice=os.getpriority(os.PRIO_PROCESS,0),log_sha256=sha(log))
    receipt.write_text(json.dumps(record,indent=2)+"\n")
    return status


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("work","reference","rscript","jar"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--jar-sha256",required=True)
    args=p.parse_args()
    work=args.work.resolve(strict=True)
    args.reference=args.reference.resolve(strict=True);args.rscript=args.rscript.absolute();args.jar=args.jar.resolve(strict=True)
    os.umask(0o077)
    if os.getpriority(os.PRIO_PROCESS,0)<10:
        os.nice(10-os.getpriority(os.PRIO_PROCESS,0))
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
    if sha(args.jar)!=args.jar_sha256: raise ValueError("Wrong packaged software checksum")
    ref=load(work/"reference-summary.json")
    selection=load(work/"inputs/cohort-summary.json")
    for name,value in ref["object_sha256"].items():
        if sha(work/"objects"/name)!=value: raise ValueError("Changed input object: "+name)
    with (work/"queue.lock").open("a") as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        outcomes={}
        for key in DONORS:
            print("Starting or verifying",key,flush=True)
            statuses={phase:run(args,work,key,phase,env) for phase in ("direct","packaged")}
            entry=dict(exit_codes=statuses)
            if all(x==0 for x in statuses.values()):
                entry["comparison"]=compare(work,key)
            else:
                entry["warning"]="A required original or packaged fit failed. Inspect private per-run logs and original filtering requirements."
            outcomes[key]=entry
            (work/(key+"-comparison.json")).write_text(json.dumps(entry,indent=2)+"\n")
        out=dict(paper="P117",doi="10.1038/s41588-026-02737-1",operation="spacexr 2.2.1 first-stage doublet model",
                 code_revision="37c1dd5ff83d04663b8266f0cddba2c45becd445",seed=117,max_cores=1,
                 numerical_absolute_tolerance=TOLERANCE,jar_sha256=args.jar_sha256,
                 sample_selection=selection,reconstructed_reference=ref,results_by_donor=outcomes,
                 author_original_fit_cells={"A02996D4":135356,"D02170D2":80096,"C01939E6":94356},
                 comparison_scope="Hash-selected cells from the final published annotated atlas. The first-stage notebook used a larger preannotation population. The reported biological comparison is limited to fitted singlets and final labels mapping unambiguously to one parent. Doublets and rejects remain in original and packaged scientific output. Subsequent hierarchical fits were not run.")
        (work/"STEREO-FIRST-STAGE.json").write_text(json.dumps(out,indent=2)+"\n")
        return int(any("comparison" not in item or not item["comparison"]["within_prespecified_tolerance"] for item in outcomes.values()))


if __name__=="__main__":
    raise SystemExit(main())
