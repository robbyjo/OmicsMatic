"""Run packaged Numbat CLI and compare every cell/site with unmodified R results.

Usage: python3 native_compare.py /path/to/omicsmatic.jar /path/to/evidence
Generate inputs and expected tables first with native_reference.R in that directory.
"""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

jar=Path(sys.argv[1]).resolve()
root=Path(sys.argv[2]).resolve()
os.chdir(root)
out=Path("java")
out.mkdir(exist_ok=True)
checks={}
def run(name,op,**options):
    dest=out/name
    args=["java","-jar",str(jar),"numbat",op,"--out",str(dest)]
    for k,v in options.items():
        args.extend(["--"+k.replace("_","-"),str(v)])
    with (out/(name+".log")).open("w") as log:
        subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
    return dest

def parse(path,keys):
    with Path(path).open(newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        records={}
        for row in reader:
            key=tuple(row[k] for k in keys)
            if key in records: raise ValueError(f"Duplicate key in {path}: {key}")
            records[key]=row
    return records

def number(text):
    return float("nan") if text in ("NA","NaN","nan") else float(text)

def compare(name,actual,reference,keys,text=(),tolerance=1e-8):
    a=parse(actual,keys); b=parse(reference,keys)
    if a.keys()!=b.keys(): raise ValueError(f"{name}: mismatching row keys ({len(a)}, {len(b)})")
    deltas={}; changed={}
    for key,ref in b.items():
        for col,v in ref.items():
            if col in keys: continue
            observed=a[key][col]
            if col in text:
                if observed!=v: changed[col]=changed.get(col,0)+1
                continue
            x,y=number(observed),number(v)
            if x==y or (math.isnan(x) and math.isnan(y)): continue
            delta=abs(x-y)
            if not math.isfinite(delta): raise ValueError(f"{name}: unequal missing/infinite {col}")
            deltas[col]=max(deltas.get(col,0.0),delta)
    checks[name]={"rows":len(a),"numeric_absolute_tolerance":tolerance,
                  "max_absolute_errors":deltas,"categorical_mismatches":changed}
    if changed or max(deltas.values(),default=0)>tolerance: print(name,checks[name],flush=True)

inp=Path("inputs"); exp=Path("expected")
for mode,opts in [("default",{}),("depth",{"nu":0,"min_depth":12})]:
    dest=run("bulk-"+mode,"allele-bulk",input=inp/"alleles.tsv",**opts)
    compare("bulk-"+mode,dest/"bulk.tsv",exp/("bulk-"+mode+".tsv"),["CHROM","POS","snp_id","REF","ALT","GT","gene"])
for mode,file in [("fixed","sites-fixed.tsv"),("variable","sites.tsv")]:
    dest=run("phase-"+mode,"allele-hmm",input=inp/file)
    compare("phase-"+mode,dest/"sites.tsv",exp/("phase-"+mode+".tsv"),["CHROM","seg","POS","snp_id"],["haplo_post"])
    compare("likelihood-"+mode,dest/"likelihoods.tsv",exp/("fits-"+mode+".tsv"),["CHROM","seg"])
dest=run("segment","allele-segment",input=inp/"sites.tsv")
compare("five-state-decoding",dest/"states.tsv",exp/"states.tsv",["CHROM","seg","POS","snp_id"],["state"])
for mode in ("combined","paired"):
    dest=run("joint-"+mode,"joint-posterior",input=inp/(mode+".tsv"))
    compare("joint-"+mode,dest/"posterior.tsv",exp/"posterior.tsv",["cell","seg"],["cnv_state_mle","cnv_state_map"])
dest=run("clone","clone-posterior",clones=inp/"clones.tsv",expression=inp/"expression.tsv",alleles=inp/"allele-post.tsv")
compare("cell-calls",dest/"cells.tsv",exp/"cells.tsv",["cell"],["GT_opt","compartment_opt"])
compare("clone-posteriors",dest/"clones.tsv",exp/"clones.tsv",["cell","clone"])
passed=all(not v["categorical_mismatches"] and max(v["max_absolute_errors"].values(),default=0)<=v["numeric_absolute_tolerance"] for v in checks.values())
result={"tool":"Numbat","reference_version":"1.4.2","jar_sha256":hashlib.file_digest(jar.open("rb"),"sha256").hexdigest(),
        "inputs":"Public ATC2 thyroid-tumor example in the tagged Numbat package","checks":checks,"passed":passed}
Path("NATIVE-COMPARISON.json").write_text(json.dumps(result,indent=2)+"\n")
print("Passed" if passed else "Difference detected",len(checks),"comparisons")
sys.exit(0 if passed else 1)
