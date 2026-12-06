"""Check source-supported homogeneous float32 Parquet counts/TPM using the complete historical kidney cohort."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import pandas as pd
from original_compare import compare_expression, sha

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ["jar","inputs","source","refs","out","report"]:parser.add_argument("--"+name,type=Path,required=True)
    a=parser.parse_args()
    a.out.mkdir(parents=True)
    for name in ["reads","tpm"]:
        x=pd.read_parquet(a.inputs/(name+".parquet"))
        cast=pd.concat([x.iloc[:,:1],x.iloc[:,1:].astype("float32")],axis=1)
        cast.to_parquet(a.out/(name+".parquet"))
    counts,tpm=[a.out/(n+".parquet") for n in ["reads","tpm"]]
    gtf=a.refs/"gencode.v26.GRCh38.genes.gtf";mapping=a.inputs/"mapping.tsv"
    def run(mode):
        target=a.out/mode
        if mode=="direct":
            target.mkdir()
            cmd=[sys.executable,a.source/"qtl/src/eqtl_prepare_expression.py",tpm,counts,gtf,mapping,"audit","--parquet","-o",target]
        else:
            cmd=["java","-Xmx3g","-jar",a.jar,"gtex-pipeline","prepare-expression"+("-original" if mode=="adapter" else ""),"--tpm",tpm,"--counts",counts,"--gtf",gtf,"--sample-to-participant",mapping,"--prefix","audit","--parquet","true","--out",target]
            if mode=="adapter":cmd+=["--python",sys.executable]
        with (a.out/(mode+".log")).open("xb") as f:
            subprocess.run(list(map(str,cmd)),stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),check=True)
        return target/"audit.expression.bed.parquet"
    with ThreadPoolExecutor(max_workers=2) as pool:
        direct,native,adapter=pool.map(run,["direct","native","adapter"])
    nr=compare_expression(direct,native,"parquet");ar=compare_expression(direct,adapter,"parquet")
    result=dict(status="PASS" if nr["passed"] and ar["passed"] else "FAIL",jar_sha256=sha(a.jar),selection=json.loads((a.inputs/"selection.json").read_text()),inputs="Every original gene and sample from matched kidney counts and TPM retained. Expression columns explicitly cast to float32 and written with pandas Parquet metadata for this dtype control.",operation="TMM expression preparation with complete input and default criteria",native=nr,adapter=ar)
    with a.report.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
    if result["status"]!="PASS":raise SystemExit(2)
if __name__=="__main__":main()
