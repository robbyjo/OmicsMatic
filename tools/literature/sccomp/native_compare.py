"""Compare packaged sccomp with a donor-adjusted human HMC fit and Stan generated quantities."""
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

root=Path(sys.argv[1]).resolve()
jar=Path(sys.argv[2]).resolve()
os.chdir(root)
profile=sys.argv[3] if len(sys.argv)>3 else "source"
if profile not in ("source","chain-mapped"):raise ValueError("Unknown draw profile")
out=Path("java-"+profile)
draw_file="draws-labeled.tsv.gz" if profile=="chain-mapped" else "draws.tsv.gz"
out.mkdir(exist_ok=False)
ref=Path("reference")
def sha(p):
    with p.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()
def run(case,op,**opts):
    dest=out/case
    argv=["java","-jar",str(jar),"sccomp",op,"--out",str(dest)]
    for k,v in opts.items():argv.extend(["--"+k.replace("_","-"),str(v)])
    with (out/(case+".log")).open("w") as log:subprocess.run(argv,stdout=log,stderr=subprocess.STDOUT,check=True)
    return dest

def rows(p):
    opener=gzip.open if p.suffix==".gz" else open
    with opener(p,"rt",newline="") as f: yield from csv.DictReader(f,delimiter="\t")
def compare(actual,expected,keys,fields,tols):
    def keyed(p):
        table={}
        for row in rows(p):
            k=tuple(row[h] for h in keys)
            if k in table: raise ValueError(f"{p}: duplicate row identity")
            table[k]=row
        return table
    obs=keyed(actual);ref=keyed(expected)
    assert obs.keys()==ref.keys(),(actual,len(obs),len(ref))
    delta={}
    for field,target in fields.items():
        largest=0
        for key,row in obs.items():
            a=float(row[field]);b=float(ref[key][target])
            if a==b:continue
            error=abs(a-b)
            if not math.isfinite(error):raise ValueError(f"{field}: nonfinite difference")
            largest=max(largest,error)
        delta[field]=largest
    return {"rows":len(obs),"max_absolute_error":delta,"absolute_tolerances":tols,
            "passed":all(v<=tols[k] for k,v in delta.items())}
checks={}
for case,extra in [("default",{}),("strict",{"threshold":0.4,"false_positive_rate":0.10}),("contrast",{"contrasts":ref/"weights.tsv"})]:
    dest=run(case,"posterior-test",draws=ref/draw_file,**extra)
    fields=["lower","effect","upper","pH0","FDR"]
    checks[case]=compare(dest/"tests.tsv",ref/("test-"+case+".tsv"),["cell_group","component","parameter"],
                          {k:k for k in fields},{k:1e-11 for k in fields})
dest=run("observed","prepare",counts="counts.tsv",covariates="condition,donor")
checks["sample_totals"]=compare(dest/"samples.tsv",ref/"sample-totals.tsv",["sample"],{"exposure":"exposure"},{"exposure":0})
for mode,rlp in [("counts","r_count"),("proportions","r_proportion")]:
    dest=run("likelihood-"+mode,"likelihood",input=ref/"likelihood.tsv.gz",mode=mode)
    keys=["sample","cell_group","chain","draw"]
    checks["likelihood-"+mode]=compare(dest/"log-likelihood.tsv",ref/"likelihood.tsv.gz",keys,{"log_lik":rlp},{"log_lik":1e-8})
    if mode=="counts":
        checks["generated_stan_log_lik"]=compare(dest/"log-likelihood.tsv",ref/"likelihood.tsv.gz",keys,
                {"log_lik":"stan_log_lik"},{"log_lik":1e-6})
result={"status":"PASS" if all(v["passed"] for v in checks.values()) else "FAIL",
        "jar_sha256":sha(jar),"sccomp":"2.0.0","publication_cohort":"Independent reference GSE96583",
        "draw_identity_profile":profile,"cells":24673,"donors":8,"samples":16,"cell_groups":8,"post_warmup_draws":1000,
        "formula_composition":"~0 + condition + donor","formula_variability":"~0 + condition","checks":checks,
        "precision_note":"Stored Stan draw and log_lik CSVs use nine significant digits. The R density oracle evaluates the reloaded draws."}
(out/"NATIVE-COMPARISON.json").write_text(json.dumps(result,indent=2)+"\n")
print(result["status"],[(k,v["rows"],max(v["max_absolute_error"].values())) for k,v in checks.items()])
sys.exit(0 if result["status"]=="PASS" else 1)
