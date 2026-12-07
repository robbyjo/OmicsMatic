"""Compare the full native COAST-SS CLI with both releases' original reference tables."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def numeric(x):
    return float("nan") if x == "NA" else float(x)


def measure(x, y):
    if not math.isfinite(x) or not math.isfinite(y):
        return {"nonfinite_match": x == y or math.isnan(x) and math.isnan(y)}
    return {"absolute": abs(x-y), "log10": abs(math.log10(x)-math.log10(y)) if x>0 and y>0 else None,
            "matching_zero": (x==0)==(y==0)}


def compare(original, native):
    p, ref = load(native / "pvalues.tsv"), load(original / "pvals.tsv")
    assert [(r["test"],r["type"]) for r in p] == [(r["test"],r["type"]) for r in ref]
    stats = {a["test"]: measure(numeric(a["pval"]),numeric(b["pval"])) for a,b in zip(p,ref,strict=True)}
    effects, direct = load(native / "betas.tsv"), load(original / "betas.tsv")
    largest = 0
    for a,b in zip(effects,direct,strict=True):
        assert a["test"] == b["test"]
        for col in ("beta","se"):
            error = measure(numeric(a[col]), numeric(b[col]))
            assert error.get("nonfinite_match", True)
            largest = max(largest,error.get("absolute",0))
    return {"p_values":stats,"effect_rows":len(effects),"max_abs_effect_or_se":largest}


def commands(args):
    profiles = []
    for release in ("0.1.1.2","0.1.1.5"):
        for path in sorted((args.original / release).glob("*/case.json")):
            case = json.loads(path.read_text())
            for profile in case["summary_profiles"]:
                d = path.parent
                effects = d / ("input-without-maf.tsv" if profile in ("independent","ld_only") else "input.tsv")
                flags = ["--weights",",".join(map(str,case["weights"]))]
                if profile == "alternative":
                    flags = ["--weights","1,4,9"]
                if profile == "tuned":
                    flags = ["--weights","1,3,7","--eps","0.75","--lambda","0.9,1.1,1.25","--pval-weights","0.3,0.2,0.5"]
                ld = d/"ld.tsv" if profile not in ("independent","maf_only") else None
                key=(digest(effects),digest(ld) if ld else None,tuple(flags))
                name="-".join([release,d.name,profile])
                profiles.append((name,key,effects,ld,flags,d/profile))
    return profiles


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("original","jar","output"):
        ap.add_argument("--"+name,required=True,type=Path)
    ap.add_argument("--java",default="java")
    ap.add_argument("--workers",default=2,type=int)
    args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    profiles=commands(args)
    unique={}
    for p in profiles:
        unique.setdefault(p[1],p)

    def run(case):
        name,_,effects,ld,flags,_=case
        target=args.output/name
        cmd=[args.java,"-Xmx2g","-jar",str(args.jar),"allelic-series","summary","--input",str(effects),
             "--out",str(target),*flags]
        if ld:
            cmd+=["--ld",str(ld)]
        with (args.output/(name+".log")).open("x") as log:
            result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=1800)
        print(name,result.returncode,flush=True)
        return target,result.returncode

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        outputs=dict(zip(unique,pool.map(run,unique.values()),strict=True))
    data={"jar_sha256":digest(args.jar),"unique_native_analyses":len(unique),"profiles":{}}
    failures=[]
    for name,key,effects,ld,flags,original in profiles:
        path,code=outputs[key]
        result={"exit":code,"effect_sha256":key[0],"ld_sha256":key[1],"options":flags}
        if code:
            failures.append(name+" returned exit "+str(code))
        else:
            result.update(compare(original,path))
            if result["max_abs_effect_or_se"]>1e-9:
                failures.append(name+" effect or standard error")
            for test,err in result["p_values"].items():
                if (not err.get("nonfinite_match",True) or not err.get("matching_zero",True)
                    or (err.get("log10") or 0)>0.005 or err.get("absolute",0)>1e-4):
                    failures.append(name+" "+test)
        data["profiles"][name]=result
    data["status"]="FAIL" if failures else "PASS"
    data["disagreements"]=failures
    (args.output/"comparison.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    return int(bool(failures))


if __name__=="__main__":
    raise SystemExit(main())
