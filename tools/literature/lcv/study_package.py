"""Run the packaged native and original genome-wide LCV profiles; verify independent allele alignment."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as handle:
        digest=hashlib.sha256()
        for chunk in iter(lambda:handle.read(4<<20),b""): digest.update(chunk)
        return digest.hexdigest()


def run(stage,trait,jar,expected):
    assert sha(jar)==expected
    root=stage/"analysis"; result=root/"packaged"; result.mkdir(exist_ok=True)
    direct=root/"pairs"/(trait+".tsv.gz")
    def execute(operation,dest,**kwargs):
        cmd=["java","-Xmx5g","-jar",str(jar),"lcv",operation,"--out",str(dest)]
        for k,v in kwargs.items():cmd.extend(["--"+k,str(v)])
        with dest.with_suffix(".log").open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    if trait in ("GORD","PUD","IBS","GSD"):
        h=result/("harmonize-"+trait)
        execute("harmonize",h,trait1=root/"MDD2025.munged.tsv.gz",trait2=root/(trait+".munged.tsv.gz"),ld=root/"ld.tsv.gz")
        count=0;max_err=0
        with gzip.open(direct,"rt") as a,(h/"aligned.tsv").open() as b:
            lhs=csv.DictReader(a,delimiter="\t");rhs=csv.DictReader(b,delimiter="\t")
            while True:
                x=next(lhs,None);y=next(rhs,None)
                if x is None or y is None:
                    assert x is y is None
                    break
                assert all(x[k]==y[k] for k in ("SNP","CHR","BP"))
                max_err=max(max_err,*[abs(float(x[k])-float(y[k])) for k in ("L2","Z1","Z2")]);count+=1
        assert max_err<1e-14
        (result/("harmonization-"+trait+".json")).write_text(json.dumps(dict(variants=count,max_abs=max_err,all_keys_in_identical_order=True))+"\n")
    for op in ("fit","original"):
        params={"input":direct,"blocks":100}
        if op=="original":params["source"]=Path.home()/".local/opt/omicsmatic/lcv/39950a8b9c67d812a5f7ec8a1df6951942cb258e/R"
        execute(op,result/(op+"-"+trait),**params)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("trait")
    p.add_argument("jar",type=Path);p.add_argument("expected");a=p.parse_args();run(a.stage,a.trait,a.jar,a.expected)
