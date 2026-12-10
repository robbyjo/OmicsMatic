"""Compare the conditioned Java fit to the paper-era R optimizer on the original qualification cases."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def rows(path):
    with path.open(encoding="utf8") as source:
        return list(csv.DictReader(source,delimiter="\t"))


def digest(path):
    with path.open("rb") as source:return hashlib.file_digest(source,"sha256").hexdigest()


def run(a):
    a.work.mkdir();results={}
    for scenario in rows(a.original/"direct/scenarios.tsv"):
        name=scenario["name"];inputs=a.original/"direct"/name;out=a.work/name
        cmd=["java","-Xmx256m","-jar",str(a.jar),"temr","fit","--convention","package-0.1.0",
             "--instruments",str(inputs/"instruments.tsv"),"--populations",scenario["populations"],"--out",str(out)]
        if scenario["rho"]=="supplied": cmd+=["--rho",str(inputs/"rho.tsv")]
        subprocess.run(cmd,check=True,capture_output=True)
        model=rows(out/"temr.tsv")
        s=dict(optimizer=scenario["method"],source_error=scenario["direct_error"],source_status=int(scenario["direct_status"]),
               native_status=[r["status"] for r in model],instruments_sha256=digest(inputs/"instruments.tsv"))
        results[name]=s
        if s["source_status"]!=0:continue
        ref=rows(inputs/"direct-temr.tsv")
        if [r["population"] for r in model]!=[r["population"] for r in ref]:raise ValueError(name)
        stats={(r["population"],r["method"]):r for r in rows(out/"population-estimates.tsv")}
        delta=[]
        for r in rows(a.original/"packaged"/name/"population-estimates.tsv"):
            fit=stats[r["population"],r["method"]]
            for key in ("beta","se","statistic","p_value"):
                x,y=float(fit[key]),float(r[key]);delta.append(abs(x-y)/(1+abs(y)))
        s["population_regression_fields"]=len(delta);s["regression_max_scaled_difference"]=max(delta)
        if not all(math.isfinite(e) and e<1e-9 for e in delta):raise ValueError(("Registration mismatch",name,s))
        s["targets"]=[]
        for n,r in zip(model,ref):
            if n["status"]!="OK":raise ValueError(("Undefined target",name))
            b,rb=float(n["beta"]),float(r["beta"])
            l,rl=float(n["signed_package_stat"]),float(r["stat"])
            s["targets"].append(dict(population=r["population"],native_beta=b,original_beta=rb,absolute_beta_difference=abs(b-rb),
                                     native_signed_stat=l,original_signed_stat=rl,scaled_stat_difference=abs(l-rl)/(1+abs(rl)),
                                     native_p=float(n["p_value"]),source_p=float(r["p_value"])))
    report=dict(jar_sha256=digest(a.jar),r_version="4.3.2",original_version="0.1.0",scenarios=results,
                scope="For the two- and four-population simulations the original qualification uses the author-generated exposure and outcome coefficients and supplies SE_X=0.02.",
                regression_fields_compared=sum(v.get("population_regression_fields",0) for v in results.values()),
                regression_max_scaled_difference=max(v.get("regression_max_scaled_difference",0) for v in results.values()),
                script_sha256=digest(Path(__file__)))
    with a.receipt.open("x",encoding="utf8") as f:json.dump(report,f,indent=2,allow_nan=False);f.write("\n")
    print(report["regression_fields_compared"],report["regression_max_scaled_difference"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","original","work","receipt"):p.add_argument(k,type=Path)
    run(p.parse_args())
