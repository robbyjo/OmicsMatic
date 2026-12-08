"""Compare packaged TISSUE with unmodified source on mouse spatial profiles."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(2**20),b""):
            h.update(chunk)
    return h.hexdigest()


def matrix(path):
    return pd.read_csv(path,sep="\t",index_col=0,dtype={"cell_id":str},float_precision="round_trip")


def panel(args):
    source=args.input
    expected=args.oracle
    args.out.mkdir(parents=True,exist_ok=False)
    java=["java","-Xmx3g","-jar",str(args.jar),"tissue"]
    def run(options, dest):
        with (args.out/(dest+".log")).open("w") as log:
            subprocess.run(java+options+["--out",str(args.out/dest)],stdout=log,stderr=subprocess.STDOUT,check=True)
    options=["intervals","--release",args.release,"--predicted",str(source/"predicted.tsv"),
             "--observed",str(source/"observed.tsv"),"--calibration-genes",str(source/"calibration.txt"),
             "--weight",args.weight,"--alpha",str(args.alpha),"--symmetric",str(args.symmetric).lower()]
    if args.mean_normalized: options+=["--mean-normalized","true"]
    gfile=expected/"graph.tsv"
    if args.graph=="source":
        options+=["--graph",str(gfile)]
    else:
        run(["graph","--coordinates",str(source/"coordinates.tsv"),"--neighbors","15"],"graph")
        options+=["--coordinates",str(source/"coordinates.tsv"),"--neighbors","15"]
    if args.groups=="source":
        options+=["--groups",str(expected/"groups.tsv")]
    else:
        options+=["--grouping","kmeans_gene_cell","--k",str(args.k),"--k2",str(args.k2),"--seed",str(args.seed)]
        if args.pc:options+=["--n-pc",str(args.pc)]
        if args.pc2:options+=["--n-pc2",str(args.pc2)]
    run(options,"native")
    report={"status":"PASS","name":args.out.name,"jar_sha256":sha(args.jar),"source_profile":expected.name,"args":options,
            "numeric":{},"input_sha256":{p.name:sha(p) for p in [source/"predicted.tsv",source/"observed.tsv",
                                                   source/"calibration.txt",source/"coordinates.tsv"]}}
    if args.graph!="source":
        def edges(p):
            x=pd.read_csv(p,sep="\t",dtype={"cell_id":str,"neighbor":str});return set(zip(x.cell_id,x.neighbor,x.weight))
        actual,ref=edges(args.out/"graph"/"graph.tsv"),edges(gfile)
        report["graph"]={"source_edges":len(ref),"extra_edges":len(actual-ref),"missing_edges":len(ref-actual)}
        if actual!=ref:report["status"]="DISCREPANCY"
    for key in ["groups","scores","residuals","variability","lower","upper"]:
        pa=args.out/"native"/(key+".tsv");po=expected/(key+".tsv")
        left,right=matrix(pa),matrix(po)
        assert left.index.equals(right.index) and left.columns.equals(right.columns),key
        a,b=left.to_numpy(),right.to_numpy()
        finite=np.isfinite(a)&np.isfinite(b)
        missing=int((np.isnan(a)!=np.isnan(b)).sum()+(np.isposinf(a)!=np.isposinf(b)).sum()+(np.isneginf(a)!=np.isneginf(b)).sum())
        delta=np.abs(a[finite]-b[finite])
        row={"values":int(a.size),"nonfinite_status_differences":missing,"maximum_absolute_difference":float(np.max(delta)) if len(delta) else 0,
             "above_1e-8":int((delta>1e-8).sum()),"java_sha256":sha(pa),"original_sha256":sha(po)}
        if key=="groups":
            relation=set(zip(a[finite].tolist(),b[finite].tolist()))
            row["equivalent_partition"]=len(relation)==len(set(a[finite]))==len(set(b[finite]))
            if not row["equivalent_partition"]:report["status"]="DISCREPANCY"
        elif row["above_1e-8"]: report["status"]="DISCREPANCY"
        if missing:report["status"]="DISCREPANCY"
        report["numeric"][key]=row
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(args.out.name,report["status"],[(k,r["above_1e-8"],round(r["maximum_absolute_difference"],10)) for k,r in report["numeric"].items()],report.get("graph",""))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["jar","input","oracle","out"]:
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--release",choices=["p009","1.0.1"],required=True)
    p.add_argument("--alpha",type=float,default=.33)
    p.add_argument("--weight",default="exp_cos")
    p.add_argument("--symmetric",action="store_true")
    p.add_argument("--mean-normalized",action="store_true")
    p.add_argument("--graph",choices=["native","source"],default="native")
    p.add_argument("--groups",choices=["native","source"],default="native")
    p.add_argument("--k",type=int,default=4)
    p.add_argument("--k2",type=int,default=2)
    p.add_argument("--pc",type=int)
    p.add_argument("--pc2",type=int)
    p.add_argument("--seed",type=int,default=0)
    panel(p.parse_args())
