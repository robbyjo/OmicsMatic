#!/usr/bin/env python3
"""Compare native cohort results with the unmodified v0.9.0 Python scripts."""
import argparse, csv, hashlib, json, math, subprocess
from pathlib import Path

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def compare(expected,actual):
    with expected.open() as a,actual.open() as b:
        source=csv.DictReader(a,delimiter="\t")
        java=csv.DictReader(b,delimiter="\t")
        assert source.fieldnames==java.fieldnames
        rows=0
        for x,y in zip(source,java,strict=True):
            for key in x:
                if key in ("pvalue","bonf_pvalue"):
                    assert math.isclose(float(x[key]),float(y[key]),abs_tol=3e-15,rel_tol=5e-13),(key,x[key],y[key])
                elif key=="counts" and "pvalue" in x:
                    lhs=[s.rsplit(":",1) for s in x[key].split(",") if s]
                    rhs=[s.rsplit(":",1) for s in y[key].split(",") if s]
                    for (s,v),(t,w) in zip(lhs,rhs,strict=True):
                        assert s==t and float(v)==float(w)
                else:
                    assert x[key]==y[key],(key,x[key],y[key])
            rows+=1
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("scripts","python","jar","profile","manifest","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--targets",type=Path)
    a=p.parse_args()
    a.out.mkdir()
    checked=[]
    for kind in ["locus","motif"]:
        threshold="--min-inrepeat-reads" if kind=="locus" else "--min-inrepeat-read-pairs"
        modes=[("normal","casecontrol",[]),("zero-cutoff","casecontrol",[threshold,"0"]),
               ("source-permute","casecontrol",["--test-params","permute_101",threshold,"0"]),("outlier","outlier",[])]
        if a.targets and kind=="locus":
            modes.extend([("targeted","casecontrol",["--target-regions",a.targets,threshold,"0"]),
                          ("targeted-outlier","outlier",["--target-regions",a.targets])])
        for label,script,extra in modes:
            group=a.out/(kind+"-"+label);group.mkdir();orig=group/"source.tsv"
            mode=("case-control" if script=="casecontrol" else script)+"-"+kind
            common=["--manifest",a.manifest,"--multisample-profile",a.profile,*extra]
            commands=[[a.python,a.scripts/(script+".py"),kind,*common,"--output",orig],
                      ["java","-Xmx512m","-jar",a.jar,"expansionhunter-denovo",mode,*common,"--out",group/"java"]]
            for index,cmd in enumerate(commands):
                with (group/(str(index)+".log")).open("w") as log:
                    subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
            n=compare(orig,group/"java/results.tsv")
            summary=next(csv.DictReader((group/"java/summary.tsv").read_text().splitlines(),delimiter="\t"))
            assert int(summary["reported"])==n
            checked.append(dict(profile=kind+"-"+label,matched_rows=n,features_tested=int(summary["tested"])))
    versions=subprocess.check_output([a.python,"-c","import numpy,scipy;print(numpy.__version__,scipy.__version__)"],text=True).strip()
    assert versions=="1.17.1 1.3.1",versions
    receipt=dict(status="PASS",tag="v0.9.0",numpy="1.17.1",scipy="1.3.1",jar_sha256=sha(a.jar),
                input_profile_sha256=sha(a.profile),manifest_sha256=sha(a.manifest),comparisons=checked)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":
    main()
