#!/usr/bin/env python3
"""Check native univariate fits against each original release's independent full-background oracle."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def rows(path, key):
    with path.open() as stream:
        return {row[key]:row for row in csv.DictReader(stream,delimiter="\t")}


def main():
    p=argparse.ArgumentParser()
    for arg in ("jar","qualified","work","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    args=p.parse_args()
    args.work.mkdir(exist_ok=False)
    if args.out.exists():
        raise FileExistsError(args.out)
    h=hashlib.sha256()
    with args.jar.open("rb") as f:
        h=hashlib.file_digest(f,"sha256")
    result={"jar_sha256":h.hexdigest(),"cases":{}}
    controls=[
        ("normal","normal",False,False,".05","1e-8"),
        ("davies","davies",False,False,".05","1e-8"),
        ("hybrid","hybrid",False,False,".5","1e-8"),
        ("normal-subset","normal",True,False,".05","1e-8"),
        ("normal-covariate","normal",True,True,".05","1e-8"),
        ("davies-subset","davies",True,True,".05","1e-5"),
        ("hybrid-subset","hybrid",True,False,".5","1e-8"),
    ]
    base=args.qualified/"2.0.3"
    for name,method,subset,cov,threshold,acc in controls:
        dest=args.work/name
        cmd=["java","-jar",str(args.jar),"mvmapit","univariate","--genotypes",str(base/"X.tsv"),
             "--phenotypes",str(base/"Y.tsv"),"--trait","trait","--test",method,
             "--threshold",threshold,"--accuracy",acc,"--out",str(dest)]
        if subset:
            cmd+=["--variants",str(base/"selected.txt")]
        if cov:
            cmd+=["--covariates","age_control"]
        with (args.work/(name+".log")).open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        native=rows(dest/"results.tsv","variant")
        assert native["constant"]["status"]=="CONSTANT_VARIANT"
        result["cases"][name]={}
        for version in ("2.0.3","2.0.4"):
            direct=rows(args.qualified/version/(name+".tsv"),"id")
            comparison={}
            for source,target in (("p","p_value"),("PVE","pve")):
                errors=[abs(float(direct[i][source])-float(native[i][target]))
                        for i in direct if direct[i][source] not in ("NA","NaN") and i in native]
                assert len(errors)==(3 if subset else 19)
                assert all(math.isfinite(v) for v in errors)
                comparison[target]={"finite_pairs":len(errors),"maximum_absolute_error":max(errors)}
            result["cases"][name][version]=comparison
    result["status"]="PASS" if all(f["maximum_absolute_error"]<=1e-6 for case in result["cases"].values()
                                   for release in case.values() for f in release.values()) else "DISCREPANCY"
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
