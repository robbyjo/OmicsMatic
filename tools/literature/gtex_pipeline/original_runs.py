"""Run the two untouched Broad programs or the corresponding OmicsMatic public commands on identical fixed inputs."""
import argparse
import concurrent.futures
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

def specimens(refs,inputs):
    for tier in ["genes","isoforms"]:
        metrics=["expected_count","TPM","FPKM"]+(["IsoPct"] if tier=="isoforms" else [])
        for parquet in [False,True]:
            yield dict(case="encode-"+tier+("-parquet" if parquet else "-text"),category="aggregate",parquet=parquet,tier=tier,metrics=metrics,chunk_size=500 if parquet else 1,list=inputs/(tier+".list"))
    gtf=refs/"gencode.v26.GRCh38.genes.gtf"
    gct=lambda name:inputs/(name+".gct.gz")
    for name,method,parquet,subset,threshold,pq_input,chrom,convert in [
        ("kidney-tmm","tmm",False,False,False,False,False,False),
        ("kidney-qn","qn",False,False,False,False,False,False),
        ("kidney-tmm-parquet","tmm",True,False,False,True,False,False),
        ("kidney-qn-subset","qn",True,True,True,True,True,True),
        ("kidney-tmm-subset","tmm",False,True,True,False,True,False),
    ]:
        yield dict(case=name,category="expression",parquet=parquet,method=method,tpm=inputs/"tpm.parquet" if pq_input else gct("tpm"),counts=inputs/"reads.parquet" if pq_input else gct("reads"),gtf=gtf,map=inputs/"mapping.tsv",ids=inputs/"sample-ids.txt" if subset else None,chrs=inputs/"chromosomes.txt" if chrom else None,threshold=threshold,convert=convert)

def run(case,a):
    dest=a.out/case["case"]; dest.parent.mkdir(parents=True,exist_ok=True)
    prefix=a.prefix
    c=case
    direct=a.mode=="direct"
    if direct:
        cmd=[sys.executable,str(a.source/("rnaseq/src/aggregate_rsem_results.py" if c["category"]=="aggregate" else "qtl/src/eqtl_prepare_expression.py"))]
        dest.mkdir()
    else:
        name="aggregate-rsem" if c["category"]=="aggregate" else "prepare-expression"
        cmd=["java","-Xmx5g","-jar",str(a.jar),"gtex-pipeline",name+("-original" if a.mode=="adapter" else "")]
        if a.mode=="adapter":cmd+=["--python",sys.executable]
    if c["category"]=="aggregate":
        if direct:cmd += [c["list"],*c["metrics"],prefix,"--chunk_size",str(c["chunk_size"]),"-o",dest]
        else:cmd += ["--rsem-list",c["list"],"--columns",",".join(c["metrics"]),"--prefix",prefix,"--chunk-size",str(c["chunk_size"]),"--out",dest]
    else:
        if direct:cmd += [c["tpm"],c["counts"],c["gtf"],c["map"],prefix,"--normalization_method",c["method"],"-o",dest]
        else:cmd += ["--tpm",c["tpm"],"--counts",c["counts"],"--gtf",c["gtf"],"--sample-to-participant",c["map"],"--prefix",prefix,"--normalization-method",c["method"],"--out",dest]
        if c["ids"]:cmd+=["--sample_ids" if direct else "--sample-ids",c["ids"]]
        if c["chrs"]:cmd+=["--chrs",c["chrs"]]
        if c["convert"]:cmd+=["--convert_tpm"] if direct else ["--convert-tpm","true"]
        if c["threshold"]:
            for k,v in [("count_threshold","31"),("tpm_threshold","1.2"),("sample_frac_threshold","0.45")]:cmd += ["--"+(k if direct else k.replace("_","-")),v]
    if c["parquet"]:cmd+=["--parquet"] if direct else ["--parquet","true"]
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1")
    with (a.out/(c["case"]+".log")).open("xb") as f:
        r=subprocess.run([str(v) for v in cmd],stdout=f,stderr=subprocess.STDOUT,env=env)
    print(c["case"],r.returncode,flush=True)
    return c["case"],r.returncode

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ["refs","inputs","source","out"]:p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--mode",choices=["direct","adapter","native"],required=True);p.add_argument("--jar",type=Path);p.add_argument("--case",action="append",default=[]);p.add_argument("--prefix",default="audit");p.add_argument("--jobs",type=int,default=2)
    a=p.parse_args()
    if a.mode!="direct" and not a.jar:p.error("Select the built JAR")
    cs=[c for c in specimens(a.refs,a.inputs) if not a.case or c["case"] in a.case]
    if not cs or (a.case and set(a.case)!={c["case"] for c in cs}):p.error("Invalid case")
    a.out.mkdir(parents=True,exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as ex:records=dict(ex.map(lambda c:run(c,a),cs))
    with (a.out/("runs"+"".join("-"+v for v in a.case)+".json")).open("x") as f:
        json.dump(records,f,indent=2);f.write("\n")
    if any(records.values()):raise SystemExit(2)

if __name__=="__main__":main()
