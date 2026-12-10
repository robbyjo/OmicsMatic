"""Fit the four-population Pan-UKB MCHC/hypertension benchmark on a target-specific SNP set."""
import argparse
import csv
import hashlib
import json
import subprocess
from collections import Counter
from pathlib import Path

POPS=("EAS","AFR","AMR","EUR")

def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))

def keyed(path):
    rows=read(path)
    out={":".join(r[k] for k in ("chr","pos","ref","alt")):r for r in rows}
    if len(out)!=len(rows): raise ValueError("Repeated forward-allele key")
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","exposure","outcome","selection","rscript","library","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    a.out.mkdir()
    x,y=keyed(a.exposure),keyed(a.outcome)
    rows=read(a.selection)
    exclusions=Counter()
    panel=a.out/"harmonized.tsv"
    with panel.open("x") as f:
        print("snp","population","effect_allele","other_allele","beta_x","se_x","beta_y","se_y",sep="\t",file=f)
        for row in rows:
            key=row["snp"]
            if key not in y: exclusions["absent_outcome"]+=1;continue
            xx,yy=x[key],y[key]
            if any(xx["low_confidence_"+p]!="false" or yy["low_confidence_"+p]!="false" for p in POPS):
                exclusions["low_confidence_or_missing_in_any_population"]+=1;continue
            if any(xx["beta_"+p]=="NA" or yy["beta_"+p]=="NA" or xx["se_"+p]=="NA" or yy["se_"+p]=="NA" for p in POPS):
                exclusions["missing_effect_or_se"]+=1;continue
            if any(float(xx["beta_"+p])==0 or min(float(xx["se_"+p]),float(yy["se_"+p]))<=0 for p in POPS):
                exclusions["undefined_ratio_or_se"]+=1;continue
            for p in POPS:
                print(key,p,xx["alt"],xx["ref"],xx["beta_"+p],xx["se_"+p],yy["beta_"+p],yy["se_"+p],sep="\t",file=f)
    result={"selected":len(rows),"usable":len(rows)-sum(exclusions.values()),"exclusions":dict(exclusions),
            "harmonized_sha256":hashlib.sha256(panel.read_bytes()).hexdigest(),"fits":{}}
    for mode in ("paper","package-0.1.0","original"):
        dest=a.out/mode
        operation="fit-original" if mode=="original" else "fit"
        cmd=["java","-Xmx1g","-jar",str(a.jar),"temr",operation,"--instruments",str(panel),
             "--populations",",".join(POPS),"--out",str(dest)]
        if mode=="original":
            cmd+=["--rscript",str(a.rscript),"--library",str(a.library),"--method","CG","--timeout-seconds","1200"]
        else: cmd+=["--convention",mode]
        with (a.out/(mode+".log")).open("x") as log:
            proc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        status=json.loads((dest/"analysis-status.json").read_bytes())
        item={"exit_code":proc.returncode,"status":status}
        for name in ("temr.tsv","targets.tsv","resultall.tsv"):
            f=dest/name
            if f.exists():item["targets"]=read(f)
        if (dest/"WARNINGS.md").exists():item["warnings"]=(dest/"WARNINGS.md").read_text().strip()
        result["fits"][mode]=item
    (a.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":main()
