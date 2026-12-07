"""Run the packaged original CAVIAR workflow and compare its products with retained original single-trait runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
from original_direct import PLANS,sha

def run_case(job):
    root,jar,target,prefix,entry=job
    v=entry["release"];n=entry["name"];data,k,rho,gamma,hist=PLANS[n]
    d=root/"inputs"/data;dest=target/v/n;dest.parent.mkdir(exist_ok=True,parents=True)
    direct=root/"direct-final"/v/n
    args=["java","-jar",str(jar),"caviar","original","--z",str(d/"z.tsv"),"--ld",str(d/"ld.txt"),"--alignment","raw",
          "--max-causal",str(k),"--profile","p104" if v=="2.0" and n=="ddb1-one" else "standard","--model-version",v,"--gamma",str(gamma),
          "--rho",str(rho),"--executable",str(prefix/v/"bin/CAVIAR"),"--out",str(dest)]
    console=target/v/(n+".console.txt")
    if not console.exists():
        with console.open("w") as f:r=subprocess.run(args,capture_output=False,stdout=f,stderr=subprocess.STDOUT,
                env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),timeout=300)
        (target/v/(n+".exit")).write_text(str(r.returncode))
    ret=int((target/v/(n+".exit")).read_text())
    if entry["status"]!="reportable":
        if ret!=2 or (dest/"posterior.tsv").exists() or not (dest/"WARNINGS.md").exists():raise ValueError("Expected prominent unreportable scientific analysis "+str(job[-1]["name"]))
        diag=dest/"diagnostics/original";common=[]
        for p in sorted(direct.glob("model*")):
            dpath=diag/p.name.replace("model","caviar",1)
            if sha(p)!=sha(dpath):raise ValueError("Retained diagnostic product mismatch "+p.name)
            common.append(p.name)
        return dict(release=v,name=n,status="PASS",comparison=entry["status"],packaged_exit=ret,retained_raw_products_exact=common)
    if ret!=0:raise ValueError("Packaged source failed: "+n+" "+v+"; see retained console.")
    orig=dest/"original";files=[]
    for p in sorted(direct.glob("model*")):
        q=orig/p.name.replace("model","caviar",1)
        if sha(p)!=sha(q):raise ValueError("Original and packaged scientific file bytes differ: "+v+"/"+n+"/"+p.name)
        files.append(p.name)
    def read(p):
        with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))
    raw=[r.split() for r in (direct/"model_post").read_text().splitlines()];raw=[r for r in raw if r[0]!="SNP_ID"]
    sel=(direct/"model_set").read_text().splitlines();post=read(dest/"posterior.tsv");st=read(dest/"credible-set.tsv")
    if [a["rsid"] for a in st]!=sel or len(raw)!=len(post):raise ValueError("Wrong credible set or posterior axis")
    for x,p in zip(raw,post):
        if p["rsid"]!=x[0] or float(p["set_weight"])!=float(x[1]) or float(p["causal_posterior"])!=float(x[2]) or (p["selected"].lower()=="true")!=(x[0] in sel):raise ValueError("Posterior export mismatch")
    expected=[float(x) for x in (orig/"caviar_hist").read_text().split()]
    actual=read(dest/"count-histogram.tsv")
    if [int(a["causal_count"]) for a in actual]!=list(range(k+1)) or expected!=[float(a["posterior"]) for a in actual]:raise ValueError("Histogram export mismatch")
    return dict(release=v,name=n,status="PASS",comparison="reportable",variants=len(post),credible_set_size=len(sel),
        raw_products_exact=files,posterior_and_histogram_numeric_values=2*len(post)+len(expected),all_exported_numbers_exact=True,
        original_histogram_requested=hist)
def main(root,jar,target,prefix):
    target.mkdir(exist_ok=True,parents=True);stamp=target/"artifact.sha256";digest=sha(jar)
    if stamp.exists() and stamp.read_text().strip()!=digest:raise ValueError("New archive requires a new qualification directory")
    stamp.write_text(digest+"\n")
    source=json.loads((root/"ORIGINAL-DIRECT.json").read_bytes())
    jobs=[(root,jar,target,prefix,r) for r in source["results"] if r["release"]!="1.0"]
    with ThreadPoolExecutor(4) as pool:rows=list(pool.map(run_case,jobs))
    return dict(status="PASS",jar_sha256=digest,models=len(rows),reportable=sum(x["comparison"]=="reportable" for x in rows),
       original_raw_files_identical=sum(len(x.get("raw_products_exact",[])) for x in rows),diagnostic_raw_files_identical=sum(len(x.get("retained_raw_products_exact",[])) for x in rows),
       numeric_exports_identical=sum(x.get("posterior_and_histogram_numeric_values",0) for x in rows),comparisons=rows)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("root","jar","target","out"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/caviar")
    a=p.parse_args();a.out.write_text(json.dumps(main(a.root.resolve(),a.jar.resolve(),a.target.resolve(),a.prefix.expanduser()),indent=2)+"\n")
