"""Compare every released R beta-threshold column on authentic read counts under two parameter sets."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor

def call(cmd,cwd):
    cwd.mkdir(parents=True,exist_ok=False)
    with (cwd/"console.log").open("wb") as f:
        r=subprocess.run([str(x) for x in cmd],cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
    if r.returncode:raise RuntimeError("Scientific execution returned "+str(r.returncode)+" at "+cwd.name)

def counts(path):
    with path.open(newline="") as f:
        reader=csv.DictReader(f,delimiter="\t");rows=list(reader)
        names=tuple(reader.fieldnames);out={}
        for row in rows:
            key=tuple(row[c] for c in names if c!="Allele fraction threshold")
            if key in out:raise ValueError("Duplicate scientific threshold key")
            out[key]=row["Allele fraction threshold"]
        return names,out

def compare(a,b):
    names,x=counts(a);cols,y=counts(b)
    if names!=cols or x!=y:raise ValueError("Threshold disagreement")
    return {"columns":len(names),"rows":len(x),"defined_values":sum(w not in {"NA","NaN",""} for w in x.values()),"all_keys_and_text_values_equal":True}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","direct-workflow","source","rscript","full-panel","out","receipt"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--verify-completed",action="store_true",help="Compare the completed cases in --out after the direct workflow publishes its two threshold tables")
    a=p.parse_args()
    for k,v in vars(a).items():
        if isinstance(v,Path):setattr(a,k,v.resolve())
    target=a.out
    if a.verify_completed:
        if not target.is_dir():raise FileNotFoundError(target)
    else:target.mkdir(parents=True,exist_ok=False)
    original=a.direct_workflow/"published"
    pileup=original/"pileup_counts.txt"
    candidates=[f for f in (a.direct_workflow/"tasks").glob("*/*/all_variants.txt") if f.is_file() and not f.is_symlink()]
    if len(candidates)!=1:raise RuntimeError("Require one source add_specific_variants output")
    candidates=candidates[0]
    with a.full_panel.open(newline="") as f:
        ids=[row["ID"] for row in csv.DictReader(f,delimiter="\t")][:8]
    bounded=target/"bounded-real-pileup.tsv"
    with pileup.open(newline="") as f,(io.StringIO(newline="") if a.verify_completed else bounded.open("x",newline="")) as dest:
        r=csv.DictReader(f,delimiter="\t");w=csv.DictWriter(dest,fieldnames=r.fieldnames,delimiter="\t",lineterminator="\n");w.writeheader()
        n=0;libs=set()
        for row in r:
            if row["Amplicon"] in ids:w.writerow(row);n+=1;libs.add(row["ID"])
        if a.verify_completed and bounded.read_bytes()!=dest.getvalue().encode("utf-8"):raise ValueError("The recovered bounded pileup differs from the complete input")
    assert len(libs)==12 and n>0
    base=["java","-jar",a.jar,"ampliconseq","fit-noise-original","--source",a.source,"--rscript",a.rscript]
    custom=["--minimum-depth","64","--exclude-highest-fraction","0.05","--maximum-allele-fraction","0.08","--minimum-number-for-fitting","5","--chunk-size","100000","--read-chunk-size","100000"]
    eligible=target/"custom-direct";configured=target/"custom-adapter";full=target/"default-adapter"
    jobs=[(base+["--pileup-counts",pileup,"--variants",candidates,"--out",full],target/"run-default"),
          ([a.rscript,"--vanilla",a.source/"bin/compute_background_noise_thresholds.R","--pileup-counts",bounded,"--position-thresholds",eligible/"position-thresholds.tsv","--library-thresholds",eligible/"library-thresholds.tsv",*custom],eligible),
          (base+["--pileup-counts",bounded,*custom,"--out",configured],target/"run-custom")]
    if not a.verify_completed:
        with a.jar.open("rb") as stream:artifact=hashlib.file_digest(stream,"sha256").hexdigest()
        (target/"producer-sha256.txt").write_text(artifact+"\n")
        with ThreadPoolExecutor(max_workers=3) as e:list(e.map(lambda j:call(*j),jobs))
    for directory in (configured,full):
        raw=json.loads((directory/"original-result.json").read_text())
        if raw["status"]!="PASS" or raw["operation"]!="fit-noise-original":raise ValueError("Missing completed model")
    with a.jar.open("rb") as stream:assert hashlib.file_digest(stream,"sha256").hexdigest()==(target/"producer-sha256.txt").read_text().strip()
    tests={}
    for name,xd,yd,raw in (("default_full_candidate_restricted",original,full,True),("custom_eight_source_amplicons",eligible,configured,False)):
        test={k:compare(xd/(k+"_noise_thresholds.txt" if raw else k+"-thresholds.tsv"),yd/(k+"-thresholds.tsv")) for k in ("position","library")}
        test.update(status="PASS",direct_exit=0,packaged_exit=0)
        tests[name]=test
    if not all(tests["custom_eight_source_amplicons"][k]["defined_values"] for k in ("position","library")):
        raise RuntimeError("The custom control requires actually estimated biological thresholds")
    with a.jar.open("rb") as f:h=hashlib.file_digest(f,"sha256").hexdigest()
    a.receipt.write_text(json.dumps({"status":"PASS","jar_sha256":h,"complete_libraries":len(libs),"bounded_pileup_rows":n,"custom_amplicons":len(ids),"cases":tests},indent=2)+"\n")

if __name__=="__main__":main()
