"""Compare study-specific direct R fits to native and original-backed packaged outputs."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def tsv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4*1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def checks(args):
    fracture=args.stage/"fracture-070"
    sims=args.stage/"simulations-090"
    rows=tsv(fracture/"fracture-fits.tsv")
    groups={}
    for row in rows:
        groups.setdefault((row["panel"],row["method"]),[]).append(row)
    simulations=[r for r in tsv(sims/"simulations.tsv") if r["replicate"]=="1"]
    cases=[]
    for (panel,method), ref in groups.items():
        op,_,kind=method.partition("-")
        options=(["--model",kind] if op=="ivw" else ["--weighting",kind,"--iterations","1000","--seed","135"]
                 if op=="median" else [])
        for engine in (["original"] if op=="median" else ["native","original"]):
            cases.append((panel,method,op,engine,options,fracture/(panel+".tsv"),args.v070,"0.7.0",ref))
    for r in simulations:
        panel=Path(r["source"]).stem
        ref=[{"term":"exposure","estimate":r["beta"],"std_error":r["se"],"p_value":r["p"]}]
        for engine in ["original","native"]:
            cases.append((panel,"ivw-default","ivw",engine,[],sims/(panel+".tsv"),args.v090,"0.9.0",ref))
    def run(case):
        panel,method,op,engine,options,path,lib,version,expected=case
        name=f"{panel}-{method}-{engine}"
        dest=args.out/name
        cmd=["java","-Xmx192m","-jar",str(args.jar),"mendelian-randomization",
             op+("-original" if engine=="original" else ""),"--input",str(path),"--out",str(dest),*options]
        if engine=="original":
            rscript=(args.rscript070 if version=="0.7.0" and args.rscript070 else args.rscript)
            cmd.extend(["--library",str(lib),"--rscript",str(rscript),"--require-version",version])
        finished=subprocess.run(cmd,capture_output=True,text=True)
        if finished.returncode:
            raise RuntimeError(f"{name} failed ({finished.returncode}): {finished.stderr[-2500:]}")
        result=dest/("estimates.tsv" if engine=="original" else op+".tsv")
        actual=tsv(result)
        assert len(actual)==len(expected)
        largest=logp=0.
        for observed,ref in zip(actual,expected):
            if op=="egger":
                assert (ref["term"]=="intercept") == ("intercept" in observed["term"]), (name,observed)
            fields=["estimate","std_error","p_value"] + (["ci_lower","ci_upper"] if "ci_lower" in ref else [])
            for col in fields:
                v,w=float(observed[col]),float(ref[col])
                delta=abs(v-w)/max(1,abs(w))
                if not math.isfinite(delta) or delta>2e-9:
                    raise ValueError((name,col,v,w))
                largest=max(delta,largest)
                if col=="p_value":
                    if v==0 or w==0:
                        assert v==w, (name,"underflow",v,w)
                    else:
                        logp=max(logp,abs(math.log10(v)-math.log10(w)))
                        assert logp<1e-8,(name,"log10 P value",v,w)
        return {"case":name,"rows":len(actual),"checked_fields":len(actual)*len(fields),
                "max_scaled_difference":largest,"max_absolute_log10_p_difference":logp,
                "input_sha256":digest(path),"output_sha256":digest(result)}
    args.out.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        checked=list(pool.map(run,cases))
    return {"status":"PASS","jar_sha256":digest(args.jar),"comparisons":checked,
            "study_fit_counts":{"fracture_direct":len(groups),"simulation_source_panel":len(simulations),
                                "published_p177_seeds_recovered":0},
            "source_comparator_seeded_fits":len(tsv(sims/"simulations.tsv"))}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["stage","out","jar","rscript","v070","v090"]:
        p.add_argument("--"+k,required=True,type=Path)
    p.add_argument("--rscript070",type=Path,help="Optional separate R executable for the P135 historical library")
    p.add_argument("--workers",type=int,default=3)
    args=p.parse_args()
    record=checks(args)
    (args.out/"STUDY-PACKAGE.json").write_text(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
