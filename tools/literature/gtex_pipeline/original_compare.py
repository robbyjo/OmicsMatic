"""Check complete released tables, logical Parquet axes, tabix reachability and expression against direct Broad and GTEx."""
import argparse
import gzip
import hashlib
import json
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from original_runs import specimens

TOL=2e-12
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def gz_digest(path,skip=False):
    h=hashlib.sha256()
    with gzip.open(path,"rb") as f:
        if skip:f.readline()
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def tabix(path):
    names=subprocess.check_output(["tabix","-l",str(path)],text=True).splitlines()
    if not names or len(names)!=len(set(names)):raise ValueError("Incomplete or invalid tabix dictionary")
    h=hashlib.sha256()
    with subprocess.Popen(["tabix",str(path),*names],stdout=subprocess.PIPE) as q:
        for b in iter(lambda:q.stdout.read(1<<20),b""):h.update(b)
        if q.wait():raise ValueError("tabix failed")
    return len(names),h.hexdigest()==gz_digest(path,skip=True)

def parquet(path):
    schema=pq.ParquetFile(path).schema_arrow
    if b"pandas" not in schema.metadata:raise AssertionError("Missing pandas metadata: "+str(path))
    info=json.loads(schema.metadata[b"pandas"])
    return pd.read_parquet(path),info["index_columns"],[(f.name,str(f.type)) for f in schema]

def values(a,b):
    if a.shape!=b.shape:return dict(value_shape=False,pass_values=False)
    if a.size==0:return dict(value_shape=True,values=0,pass_values=True)
    x=np.asarray(a,dtype=np.float64);y=np.asarray(b,dtype=np.float64)
    same_nan=np.array_equal(np.isnan(x),np.isnan(y))
    same_inf=np.array_equal(np.isposinf(x),np.isposinf(y)) and np.array_equal(np.isneginf(x),np.isneginf(y))
    m=np.isfinite(x)&np.isfinite(y)
    max_err=float(np.max(np.abs(x[m]-y[m]))) if m.any() else 0.0
    return dict(value_shape=True,values=int(x.size),finite_values=int(m.sum()),equal_values=int(((x==y)|(np.isnan(x)&np.isnan(y))).sum()),same_nonfinite_locations=bool(same_nan and same_inf),max_abs_error=max_err,pass_values=bool(same_nan and same_inf and max_err<=TOL))

def compare_expression(original,new,fmt):
    if fmt=="parquet":
        a,ix,sch=parquet(original);b,nix,nsch=parquet(new)
        same_index=(a.index.equals(b.index) and list(a.index.names)==list(b.index.names) and ix==nix)
        schema_equal=sch==nsch
        info=dict(pandas_index_equal=same_index,arrow_fields_equal=schema_equal,pandas_dtypes_equal=list(a.dtypes.astype(str))==list(b.dtypes.astype(str)))
    else:
        a=pd.read_csv(original,sep="\t",float_precision="round_trip");b=pd.read_csv(new,sep="\t",float_precision="round_trip")
        an,ai=tabix(original);bn,bi=tabix(new)
        info=dict(original_tabix_chromosomes=an,test_tabix_chromosomes=bn,complete_tabix_readback=bool(an==bn and ai and bi))
    axes= (a.columns.equals(b.columns) and a.iloc[:,:4].equals(b.iloc[:,:4]))
    if not axes and a.columns.equals(b.columns) and not a.iloc[:,:4].duplicated().any() and not b.iloc[:,:4].duplicated().any():
        aa=a.sort_values(list(a.columns[:4])).reset_index(drop=True);bb=b.sort_values(list(b.columns[:4])).reset_index(drop=True)
        info["keys_equal_ignoring_order"]=aa.iloc[:,:4].equals(bb.iloc[:,:4])
        if info["keys_equal_ignoring_order"]: info["reordered_values"]=values(aa.iloc[:,4:],bb.iloc[:,4:])
    d=values(a.iloc[:,4:],b.iloc[:,4:])
    passed=axes and d["pass_values"] and (info["pandas_index_equal"] and info["arrow_fields_equal"] and info["pandas_dtypes_equal"] if fmt=="parquet" else info["complete_tabix_readback"])
    return dict(passed=bool(passed),rows=len(a),columns=len(a.columns),ordered_tss_gene_sample_axes_equal=bool(axes),**info,**d)

def aggregate(original,new,fmt):
    if fmt=="parquet":
        a,ax,asc=parquet(original);b,bx,bsc=parquet(new)
        factors=dict(pandas_index_equal=a.index.equals(b.index) and a.index.names==b.index.names and ax==bx,arrow_fields_equal=asc==bsc,pandas_dtypes_equal=list(a.dtypes.astype(str))==list(b.dtypes.astype(str)),equal_columns=a.columns.equals(b.columns),annotations_equal=a.iloc[:,0].equals(b.iloc[:,0]))
        d=values(a.iloc[:,1:],b.iloc[:,1:])
        return dict(passed=bool(all(factors.values()) and d["pass_values"] and d["max_abs_error"]==0.0),rows=len(a),sample_columns=len(a.columns)-1,**factors,**d)
    a=pd.read_csv(original,sep="\t",index_col=0,dtype=str)
    return dict(passed=gz_digest(original)==gz_digest(new),decompressed_byte_equal=gz_digest(original)==gz_digest(new),rows=len(a),sample_columns=len(a.columns)-1)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ["refs","inputs","direct","native","adapter","edge-direct","edge-native","edge-adapter","rsem-direct","rsem-native","rsem-adapter","jar","out"]:p.add_argument("--"+n,required=True,type=Path)
    p.add_argument("--prefix",default="audit");a=p.parse_args()
    out=dict(status="PASS",jar_sha256=sha(a.jar),selection=json.loads((a.inputs/"selection.json").read_text()),absolute_tolerance=TOL,aggregates=[],expressions=[],edge_cases=[])
    good=True
    for c in specimens(a.refs,a.inputs):
        fmt="parquet" if c["parquet"] else "text"
        name=c["case"]; ext=".parquet" if c["parquet"] else (".bed.gz" if c["category"]=="expression" else ".txt.gz")
        paths=sorted((a.direct/name).glob(a.prefix+"*"+ext))
        if len(paths)!=(len(c["metrics"]) if c["category"]=="aggregate" else 1):raise ValueError("Missing primary original: "+name)
        rec=dict(case=name,format=fmt,files=[])
        for orig in paths:
            f=dict(name=orig.name)
            for role in ["native","adapter"]:
                other=getattr(a,role)/name/orig.name
                f[role]=(aggregate if c["category"]=="aggregate" else compare_expression)(orig,other,fmt)
                good &= f[role]["passed"]
            rec["files"].append(f)
        out["aggregates" if c["category"]=="aggregate" else "expressions"].append(rec)
    hist=next(a.refs.glob("Kidney_Cortex*.bed.gz"))
    # The published tissue gzip member is distributed without a tabix index.
    orig=next((a.direct/"kidney-tmm").glob("*.bed.gz"))
    hist_df=pd.read_csv(hist,sep="\t",float_precision="round_trip")
    cur=pd.read_csv(orig,sep="\t",float_precision="round_trip")
    h=values(hist_df.iloc[:,4:],cur.iloc[:,4:])
    out["historical"]=dict(release="GTEx v8 Kidney Cortex normalized eQTL expression BED",rows=len(cur),participants=len(cur.columns)-4,ordered_axes_equal=hist_df.columns.equals(cur.columns) and hist_df.iloc[:,:4].equals(cur.iloc[:,:4]),**h)
    good &= out["historical"]["ordered_axes_equal"] and h["equal_values"]==h["values"]
    es={role:json.loads((getattr(a,"edge_"+role)/"edges.json").read_text()) for role in ["direct","native","adapter"]}
    if len(es["direct"])!=10 or any(set(e)!=set(es["direct"]) for e in es.values()):raise ValueError("Incomplete edge runs")
    for case,d in es["direct"].items():
        rec=dict(case=case,original_exit=d["exit"],expected_success=d["expected_success"])
        for role in ["native","adapter"]:
            n=es[role][case]
            if d["expected_success"]:
                ans=compare_expression(a.edge_direct/case/"audit.expression.bed.gz",getattr(a,"edge_"+role)/case/"audit.expression.bed.gz","text")
                rec[role]=dict(exit=n["exit"],**ans)
            else:rec[role]=dict(exit=n["exit"],has_output=n["has_output"],passed=d["exit"]!=0 and n["exit"]!=0 and not n["has_output"] and not d["has_output"])
            good &= rec[role]["passed"]
        out["edge_cases"].append(rec)
    out["rsem_edge_cases"]=[]
    rcs={role:json.loads((getattr(a,"rsem_"+role)/"rsem-edges.json").read_text()) for role in ["direct","native","adapter"]}
    if any(len(v["cases"])!=7 or v["status"]!="PASS" for v in rcs.values()):good=False
    for d,n,u in zip(rcs["direct"]["cases"],rcs["native"]["cases"],rcs["adapter"]["cases"],strict=True):
        identity=d["case"]==n["case"]==u["case"] and d["expected_success"]==n["expected_success"]==u["expected_success"]
        out["rsem_edge_cases"].append(dict(case=d["case"],original_exit=d["exit"],original_primary_files=d["primary_files"],native=n,adapter=u))
        good &= identity and d["passed"] and n["passed"] and u["passed"]
    out["status"]="PASS" if good else "FAIL"
    with a.out.open("x") as f:json.dump(out,f,indent=2,allow_nan=False);f.write("\n")
    if not good:raise SystemExit(2)

if __name__=="__main__":main()
