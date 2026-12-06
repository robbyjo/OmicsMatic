"""Reproduce multi-file RSEM feature unions, repeat-feature behavior and PyTables chunk-dependent sample duplicates."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
from original_compare import aggregate

CASES = [
    ("union-text",["one","two","three"],1,False,True),
    ("union-parquet",["one","two","three"],2,True,True),
    ("same-duplicates",["duplicate","duplicate2"],1,False,True),
    ("shuffled-duplicates",["duplicate","bad"],1,False,False),
    ("duplicate-sample-one-chunk",["one","one-copy"],2,False,False),
    ("duplicate-sample-separate-chunks",["one","one-copy"],1,False,True),
    ("duplicate-sample-parquet",["one","one-copy"],1,True,False),
]

def setup(inputs):
    inputs.mkdir(parents=True)
    data={
        "one":[("G2","T20,T21","123455"),("G1","T10",".0000099999498"),("G3","T30","0.0001234568")],
        "two":[("G3","T3-second","2.5"),("G4","T4-second","7.5"),("G2","T2-second","1.25")],
        "three":[("G5","T5-third","1234567"),("G4","T4-third","2.125"),("G1","T1-third","-0")],
        "duplicate":[("G1","T1","2"),("G1","T2","7"),("G2","T3","8")],
        "duplicate2":[("G1","T4","3"),("G1","T5","19"),("G2","T6","0")],
        "bad":[("G2","T1","2"),("G1","T2","7"),("G1","T3","8")],
    }
    data["one-copy"]=data["one"]
    for name,rows in data.items():
        d=inputs/name;d.mkdir()
        f=d/(("one" if name=="one-copy" else name)+".rsem.genes.results")
        f.write_text("gene_id\ttranscript_id(s)\texpected_count\tTPM\tFPKM\n"+"".join(f"{g}\t{t}\t{x}\t{x}\t{x}\n" for g,t,x in rows))
    for case,names,*_ in CASES:
        (inputs/(case+".list")).write_text("".join(str(next((inputs/n).glob("*.results")).resolve())+"\n" for n in names))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ["source","inputs","out"]:p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--mode",choices=["direct","native","adapter"],required=True);p.add_argument("--jar",type=Path);p.add_argument("--direct",type=Path)
    a=p.parse_args()
    if not a.inputs.exists():setup(a.inputs)
    a.out.mkdir(parents=True)
    records=[];ok=True
    for case,_,chunk,pq,success in CASES:
        dest=a.out/case;lst=a.inputs/(case+".list")
        if a.mode=="direct":
            dest.mkdir()
            cmd=[sys.executable,a.source/"rnaseq/src/aggregate_rsem_results.py",lst,"expected_count","TPM","FPKM","audit","--chunk_size",str(chunk),"-o",dest]
            if pq:cmd+=["--parquet"]
        else:
            cmd=["java","-Xmx2g","-jar",a.jar,"gtex-pipeline","aggregate-rsem"+("-original" if a.mode=="adapter" else ""),"--rsem-list",lst,"--columns","expected_count,TPM,FPKM","--prefix","audit","--chunk-size",str(chunk),"--out",dest]
            if a.mode=="adapter":cmd+=["--python",sys.executable]
            if pq:cmd+=["--parquet","true"]
        with (a.out/(case+".log")).open("xb") as f:
            code=subprocess.run(list(map(str,cmd)),stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,OPENBLAS_NUM_THREADS="1")).returncode
        products=sorted(dest.glob("audit.rsem_genes_*"))
        rec=dict(case=case,exit=code,expected_success=success,primary_files=len(products))
        passed=code==0 and len(products)==3 if success else code!=0
        if a.mode!="direct" and success and passed:
            real=a.direct/case
            rec["tables"]={u.name:aggregate(real/u.name,u,"parquet" if pq else "text") for u in products}
            passed &= all(r["passed"] for r in rec["tables"].values())
        if a.mode!="direct" and not success:passed &= len(products)==0
        rec["passed"]=bool(passed)
        records.append(rec);ok &= passed
    (a.out/"rsem-edges.json").write_text(json.dumps(dict(status="PASS" if ok else "FAIL",cases=records),indent=2)+"\n")
    if not ok:raise SystemExit(2)

if __name__=="__main__":main()
