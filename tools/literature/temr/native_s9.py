"""Qualify TEMR at all 79 deposited P177 S9 correlations using a generated instrument panel."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
from study_compare import WORKBOOK_SHA, workbook, data


def read(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def digest(path):
    return hashlib.file_digest(path.open("rb"),"sha256").hexdigest()


def prepare(args):
    if digest(args.workbook)!=WORKBOOK_SHA: raise ValueError("Unexpected P177 workbook")
    args.work.mkdir()
    _,sheets=workbook(args.workbook)
    source=sheets[8];names=list(source[2].values())[3:9]
    with (args.work/"s9.tsv").open("w",encoding="utf8",newline="") as out:
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow(["sheet_row","exposure","outcome","published_instruments"]+["r"+str(k) for k in range(1,7)])
        for i,row in data(source):
            writer.writerow([i,row["Exposure"],row["Outcome"],row["n(SNP)"]]+[row[x] for x in names])
    if len(read(args.work/"s9.tsv"))!=79: raise ValueError("Unexpected number of S9 rows")
    driver=Path(__file__).with_name("native_s9_reference.R")
    subprocess.run(["Rscript","--vanilla",str(driver),str(args.work),str(args.library)],check=True)


def qualify(args):
    w=args.work
    ref={(r["id"],r["mode"],r["population"]):r for r in read(w/"gaussian.tsv")}
    source={(r["id"],r["population"]):r for r in read(w/"direct-original.tsv")}
    cases=read(w/"s9.tsv")
    records=[]
    def run(job):
        h,mode=job
        case=w/f"s9-{h:02d}";dest=case/("native-"+mode)
        command=[args.java,"-Xmx256m","-jar",str(args.jar),"temr","fit","--instruments",str(w/"instruments.tsv"),
                 "--populations","EAS,AFR,HIS,EUR","--convention",mode,"--rho",str(case/"rho.tsv"),
                 "--rho-decimals","9","--out",str(dest)]
        proc=subprocess.run(command,capture_output=True,text=True)
        if proc.returncode: raise RuntimeError(command[-3:]+[proc.stderr[-1200:]])
        out=read(dest/"temr.tsv")
        if [r["population"] for r in out]!=["EAS","AFR","HIS"]: raise ValueError("Unexpected target labels")
        details=[]
        for r in out:
            pop=r["population"];gold=ref[(str(h),mode,pop)]
            regular=gold["eligible"]=="TRUE"
            if regular!=(r["status"]=="OK"):raise ValueError(("Identifiability differs",h,mode,pop,r,gold))
            maximum=0.0
            if regular:
                for field,col in (("beta","beta"),("se","se"),("lr_chisq","lr"),("log_p","log_p")):
                    v=float(r[field]);g=float(gold[col]);err=abs(v-g)/(1+abs(g))
                    if err>1e-6 or not math.isfinite(err):raise ValueError(("Conditional numerical discrepancy",h,mode,pop,field,err))
                    maximum=max(err,maximum)
            elif not r["status"].startswith("RHO_RANK_UNRESOLVED") or r["beta"]!="NA":
                raise ValueError("Missing rounding diagnostic")
            original=source[(str(h),pop)]
            details.append([h,mode,pop,regular,maximum,r,original])
        return details
    jobs=[(i,k) for i in range(1,len(cases)+1) for k in ("paper","package-0.1.0")]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for result in pool.map(run,jobs):records.extend(result)
    native=Counter("regular" if r[3] else "rounding_unresolved" for r in records)
    original=Counter();parity=[]
    for h,mode,pop,regular,err,r,d in records:
        if mode!="package-0.1.0":continue
        original[d["status"]]+=1
        if d["status"]!="returned":continue
        stat=float(d["signed"]);v=float(d["beta"]);p=float(d["p"])
        if p==0:original["literal_P_zero"]+=1
        if stat>0:original["positive_signed_stat"]+=1
        if not regular:
            original["returned_on_rounding_unresolved"]+=1;continue
        delta=abs(v-float(r["beta"]))
        gap=abs(stat-float(r["signed_package_stat"]))/(1+abs(stat))
        parity.append((delta,gap))
    report={"workbook_sha256":WORKBOOK_SHA,"jar_sha256":digest(args.jar),
            "upstream_TEMR_commit":"6566f33527c6e575aaced2840518c1a11aaa2957",
            "design":"Deterministic generated coefficients for 32 independent illustrative variants in four populations, evaluated with the 79 original S9 correlation matrices. These are method controls, not P177 per-SNP study estimates.",
            "matrix_source":"S9 off-diagonal order EUR–EAS, EUR–AFR, EUR–HIS, EAS–AFR, EAS–HIS, AFR–HIS",
            "populations":["EAS","AFR","HIS","EUR"],"generated_instruments":32,"correlation_matrices":len(cases),
            "target_results":len(records),"native_vs_independent_R":{"status_counts":dict(native),
            "fields":["beta","se","lr_chisq","log_p"],"maximum_abs_error_over_one_plus_abs_reference":max(r[4] for r in records),
            "tolerance":1e-6},"native_pleiotropy_threshold":.05,"original_method":"BFGS",
            "original_direct_status":dict(original),"regular_source_comparisons":len(parity),
            "max_abs_beta_difference_vs_source":max(d[0] for d in parity),
            "max_scaled_signed_stat_difference_vs_source":max(d[1] for d in parity),
            "source_optimization_discrepancies":[{"row":cases[h-1]["sheet_row"],"population":p,"native_beta":float(r["beta"]),
              "original_beta":float(d["beta"]),"native_stat":float(r["signed_package_stat"]),"original_stat":float(d["signed"])}
              for h,m,p,reg,e,r,d in records if m=="package-0.1.0" and reg and d["status"]=="returned" and
              (abs(float(r["beta"])-float(d["beta"]))>1e-5 or abs(float(r["signed_package_stat"])-float(d["signed"]))>1e-5*(1+abs(float(d["signed"]))))],
            "R_conditions":dict(Counter(d["diagnostic"] for d in source.values() if d["diagnostic"])),
            "ambiguous_S9_rows":[int(c["sheet_row"]) for h,c in enumerate(cases,1) if ref[(str(h),"paper","EAS")]["eligible"]!="TRUE"],
            "data_sha256":{f:digest(w/f) for f in ("s9.tsv","instruments.tsv","regressions.tsv","gaussian.tsv","direct-original.tsv")},
            "script_sha256":{n:digest(Path(__file__).with_name(n)) for n in ("native_s9.py","native_s9_reference.R","study_compare.py")}}
    with args.receipt.open("x",encoding="utf8") as out:json.dump(report,out,indent=2,allow_nan=False);out.write("\n")
    print(report["native_vs_independent_R"],report["original_direct_status"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);commands=parser.add_subparsers(dest="op",required=True)
    p=commands.add_parser("prepare");p.add_argument("workbook",type=Path);p.add_argument("library",type=Path);p.add_argument("work",type=Path)
    q=commands.add_parser("qualify");q.add_argument("work",type=Path);q.add_argument("jar",type=Path);q.add_argument("receipt",type=Path)
    q.add_argument("--jobs",type=int,default=2);q.add_argument("--java",default="java")
    options=parser.parse_args()
    (prepare if options.op=="prepare" else qualify)(options)
