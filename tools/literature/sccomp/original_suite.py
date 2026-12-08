"""Run the packaged scientific profiles and compare raw, independent original Stan numerical records."""
import argparse
import collections
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess as sp
from original_runtime import R, environment, save, sha

PROFILES={
  "kang": ("kang","~donor+condition","~1","hmc",False,2),
  "kang-path": ("kang","~condition","~1","pathfinder",False,1),
  "p228": ("p228","~condition","~condition","hmc",True,2),
  "kang-outlier": ("kang","~condition","~condition","hmc",True,2),
  "kang-vb": ("kang","~condition","~condition","variational",False,1),
  "kang-proportions": ("kang-proportions","~condition","~1","hmc",False,2),
  "p145-shrna": ("p145-shrna","~condition","~1","hmc",False,2),
  "p145-genetic": ("p145-genetic","~condition","~1","hmc",False,2)
}
def csv_science(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for line in f:
            if not line.startswith(b"#") and line.strip():
                h.update(line.rstrip()+b"\n")
    return h.hexdigest()
def original_run(root,name):
    source,composition,variability,method,outliers,cores=PROFILES[name]
    sp.run([R,"--vanilla",root/"original_direct.R",root/"human"/(source+".tsv"),root/("direct-"+name),
            composition,variability,method,str(outliers).upper(),str(cores)],check=True,cwd=root,env=environment(),
           stdout=(root/("original-"+name+".log")).open("w"),stderr=sp.STDOUT)
def run(root,jar,name,label,compare):
    src,composition,variability,method,outliers,cores=PROFILES[name]
    target=root/(label+"-"+name)
    raw=root/("direct-"+name)
    scale="proportions" if name=="kang-proportions" or name.startswith("p145-") else "counts"
    cmd=["java","-jar",jar,"sccomp","original","--"+scale,root/"human"/(src+".tsv"),"--composition",composition,
         "--variability",variability,"--method",method,"--remove-outliers",str(outliers).lower(),"--max-sampling-iterations","1000",
         "--seed","719","--cores",str(cores),"--out",target]
    with (root/(label+"-"+name+".log")).open("w") as log:
        sp.run(cmd,check=True,cwd=root,env=environment(),stdout=log,stderr=sp.STDOUT)
    assert (target/"results.tsv").read_bytes()==(raw/"source-test.tsv").read_bytes()
    stages={}
    for stage,source_stage in [("estimate","estimate"),("outlier-refit","outliers")]:
        rfiles=list((raw/source_stage).glob("*.csv"))
        bfiles=list((target/"original"/stage).glob("*.csv"))
        fingerprints=lambda xs:collections.Counter(csv_science(x) for x in xs)
        assert fingerprints(rfiles)==fingerprints(bfiles),(name,stage)
        stages[stage]=len(rfiles)
    if not compare:return dict(name=name,byte_equal_summary=True,matching_stan_csvs=stages)
    out=root/(label+"-"+name+"-compare.tsv")
    with (root/(label+"-"+name+"-restore.log")).open("w") as log:
        sp.run([R,"--vanilla",root/"original_compare.R",raw,target,out],check=True,cwd=root,env=environment(),stdout=log,stderr=sp.STDOUT)
    stats=next(csv.DictReader(out.open(),delimiter="\t"))
    fit=next(csv.DictReader((target/"fit-status.tsv").open(),delimiter="\t"))
    return dict(name=name,byte_equal_summary=True,matching_stan_csvs=stages,
                samples=int(fit["samples"]),groups=int(fit["cell_groups"]),mode=fit["method"],
                likelihood=fit["likelihood"],outlier_refit=outliers,
                **{k:(int(v) if v.isdigit() else (None if v=="NA" else v)) for k,v in stats.items()})
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha")
    p.add_argument("label");p.add_argument("cases",nargs="+",choices=PROFILES);p.add_argument("--initial",action="store_true")
    v=p.parse_args();assert sha(v.jar)==v.sha
    with ThreadPoolExecutor(2) as ex:
        records=list(ex.map(lambda n:run(v.root,v.jar,n,v.label,not v.initial),v.cases))
    save(v.root/(v.label+"-comparison.json"),dict(status="PASS",jar_sha256=v.sha,profiles=records))
