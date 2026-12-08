"""Run the packaged TISSUE methods on authentic P009 mouse inputs and the authors' reported tests."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import gzip
import csv
import json
from pathlib import Path
import subprocess


def run(stage,jar,expected,folder,intervals_only=False):
    sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==expected
    base=stage/"analysis/ventricle";out=stage/"analysis"/folder
    if not out.exists():out.mkdir();(out/"artifact.txt").write_text(sha)
    assert (out/"artifact.txt").read_text()==sha
    def execute(op,d,**args):
        dest=out/d
        cmd=["java","-Xmx6g","-jar",str(jar),"tissue",op]
        for key,val in args.items():cmd.extend(["--"+key.replace("_","-"),str(val)])
        cmd.extend(["--out",str(dest)]);stamp=out/(d+".command.json")
        if stamp.exists():
            assert json.loads(stamp.read_bytes())==cmd and dest.exists()
        else:
            with (out/(d+".log")).open("w") as handle:
                subprocess.run(cmd,stdout=handle,stderr=subprocess.STDOUT,check=True)
            stamp.write_text(json.dumps(cmd))
    def fit(i):
        d=base/("primary-"+str(i)+"-pc1")
        common=dict(observed=base/"measured.tsv.gz",predicted=d/"predicted.tsv.gz",calibration_genes=d/"calibration.txt",release="p009",weight="exp_cos",alpha=.1,symmetric="false",graph=d/"graph.tsv.gz",groups=d/"groups.tsv.gz")
        execute("intervals","native-"+str(i),**common)
        extra=dict(conditions=base/"conditions.tsv",group1="Near",group2="Far",n_imputations=100,mi_symmetric="false",seed=444) if i==0 else {}
        # Exclude Squidpy structural zeros from the sparse edge listing.
        positive=d/"graph-positive.tsv.gz"
        if not positive.exists():
            with gzip.open(d/"graph.tsv.gz","rt") as src, gzip.open(positive,"wt") as dst:
                rows=csv.DictReader(src,delimiter="\t"); writer=csv.DictWriter(dst,fieldnames=rows.fieldnames,delimiter="\t",lineterminator="\n")
                writer.writeheader();writer.writerows(row for row in rows if float(row["weight"])>0)
        execute("original","original-positive-"+str(i),**{**common,"graph":positive},**extra)
    f0=base/"primary-0-pc1";direct=base/"direct"
    def cross():
        execute("predict-spage","cross-fit",reference=base/"reference.tsv.gz",spatial=direct/"spatial-without-targets.tsv.gz",targets=direct/"targets.txt",
                calibration_genes=f0/"calibration.txt",n_pv=92,folds=10,seed=444,initial_seed=444)
    def coord():
        execute("intervals","native-from-coordinates",predicted=f0/"predicted.tsv.gz",observed=base/"measured.tsv.gz",calibration_genes=f0/"calibration.txt",release="p009",weight="exp_cos",alpha=.1,symmetric="false",coordinates=base/"coords.tsv",neighbors=15,grouping="kmeans_gene_cell",k=4,k2=1,n_pc=15,n_pc2=1,seed=444)
    def other():
        for t in sorted((stage/"analysis/published").glob("*.tsv")):execute("concordant-de","reported-"+t.stem,input=t)
        execute("evaluate","evaluation",intervals=direct/"held-intervals.tsv.gz")
    with ThreadPoolExecutor(6) as pool:
        futures=[pool.submit(f) for f in (() if intervals_only else (cross,coord,other))]+[pool.submit(fit,i) for i in range(10)]
        for f in futures:f.result()
    execute("mi-ttest","mi",predicted=f0/"predicted.tsv.gz",fit=out/"native-0",conditions=base/"conditions.tsv",group1="Near",group2="Far",n_imputations=100,rng_state=direct/"pre-mi.json",symmetric="false")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha");p.add_argument("--name",default="qualified");p.add_argument("--intervals-only",action="store_true")
    a=p.parse_args();run(a.stage,a.jar,a.sha,a.name,a.intervals_only)
