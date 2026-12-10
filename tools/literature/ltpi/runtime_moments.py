#!/usr/bin/env python3
"""Verify the released single-trait Monte Carlo estimator against truncated-normal moments."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from scipy.stats import norm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("source","out","jar"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    s,o,j=(v.absolute() for v in (a.source,a.out,a.jar))
    o.mkdir(parents=True,exist_ok=False)
    with (s/"example/prevalence.txt").open() as f:
        first=next(csv.DictReader(f,delimiter="\t"))
    target=first["TID"]; prev=float(first["prev"])
    with (s/"example/genetic_covariance_bin.txt").open() as f:
        h2=float(next(csv.DictReader(f,delimiter="\t"))[target])
    (o/"prevalence").write_text(f"TID\tprev\n{target}\t{prev}\n")
    (o/"covariance").write_text(f"{target}\n{h2}\n")
    (o/"binary").write_text(f"IID\t{target}\ncontrol\t0\ncase\t1\nunknown\tX\n")
    flags=["--bin",o/"binary","--prevalence",o/"prevalence","--gencov",o/"covariance","--nsample","31"]
    seed=147
    direct="import sys,numpy as np,random,runpy;np.random.seed(147);random.seed(147);src=sys.argv[1];sys.path.insert(0,src);sys.argv=[src+'/LTPI.py',*sys.argv[2:]];runpy.run_path(sys.argv[0],run_name='__main__')"
    # Both callers inherit the same numerical environment; each starts a fresh RNG.
    commands=[[sys.executable,"-I","-B","-c",direct,s,*flags,"--out",o/"direct"],
              ["java","-jar",j,"ltpi","binary-original",*flags,"--source-dir",s,"--python",sys.executable,
               "--seed",str(seed),"--out",o/"packaged"]]
    for idx,cmd in enumerate(commands):
        with (o/f"run-{idx}.log").open("wb") as f:
            subprocess.run(list(map(str,cmd)),check=True,stdout=f,stderr=f,timeout=180)
    alternative=list(commands[0])
    alternative[alternative.index("--nsample")+1]="47000"
    alternative[-1]=o/"direct-alternate"
    with (o/"direct-alternate.log").open("wb") as f:
        subprocess.run(list(map(str,alternative)),check=True,stdout=f,stderr=f,timeout=180)
    original=(o/"direct.config_summary").read_bytes()
    if original!=(o/"direct-alternate.config_summary").read_bytes():
        raise ValueError("Original single-trait control changed with --nsample")
    if original!=(o/"packaged/result.config_summary").read_bytes():
        raise ValueError("Seeded original and packaged single-trait estimates differ")
    cutoff=norm.ppf(1-prev)
    outcomes={}
    with (o/"direct.config_summary").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            conf=row["CONF"]
            if conf=="X":
                zmean=0; zvar=1
            else:
                zmean=norm.pdf(cutoff)/prev if conf=="1" else -norm.pdf(cutoff)/(1-prev)
                zvar=1+cutoff*zmean-zmean**2
            mean=h2*zmean
            sd=math.sqrt(h2*(1-h2)+h2*h2*zvar)
            observed_mean=float(row["EG"]); observed_sd=float(row["G_SE"])
            if abs(mean-observed_mean)>0.02 or abs(sd-observed_sd)>0.02:
                raise ValueError(f"Analytical Gaussian control failed on {conf}")
            outcomes[conf]=dict(theoretical_mean=mean,observed_mean=observed_mean,
                                theoretical_sd=sd,observed_sd=observed_sd)
    if set(outcomes)!={"0","1","X"}:
        raise ValueError("Single-trait configuration coverage")
    report=dict(status="PASS",jar_sha256=hashlib.sha256(j.read_bytes()).hexdigest(),seed=seed,
                source_config_payload_identical=True,source_nsample_arguments=[31,47000],nsample_invariant=True,actual_draws_per_configuration=1000000,
                target=target,prevalence=prev,h2=h2,absolute_tolerance=0.02,configurations=outcomes,
                statistic="G_SE in this source branch is the standard deviation of genetic liability conditional on status.")
    (o/"ORIGINAL-MOMENTS.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
