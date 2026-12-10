"""Run 24 packaged SME comparisons on the P242 source panel and public measured mouse data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess

CASES=("unmasked-3","masked-3","unmasked-one","unmasked-1","masked-1","all-unmasked","all-masked","all-ld","mouse-unmasked")
MODELS=("native","original001","original003")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("stage","jar","vectors","r001","r003","out"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--jar-sha256",required=True)
    a=p.parse_args();st=a.stage.resolve();dest=a.out.resolve();jar=a.jar.resolve()
    with jar.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=a.jar_sha256:raise ValueError("Package SHA-256 mismatch")
    dest.mkdir(parents=True,exist_ok=False)
    def run(model):
        for tag in CASES:
            mouse=tag=="mouse-unmasked"; masked=tag in ("masked-3","masked-1","all-masked","all-ld")
            fixture=st/("mouse" if mouse else "fixture")
            prefix=fixture/("mcv" if mouse else "test")
            pheno=fixture/("mcv.pheno" if mouse else "test_h2_0.5.pheno")
            ids=fixture/("all.txt" if tag.startswith("all-") else "one.txt" if tag=="unmasked-one" else "focals.txt")
            op="fit" if model=="native" else "fit-original"
            target=dest/model/tag;target.parent.mkdir(exist_ok=True)
            argv=["java","-Xmx4g","-jar",jar,"sme",op,"--bfile",prefix,"--phenotypes",pheno,
                  "--variants",ids,"--sample-key","fid-iid" if mouse else "fid","--out",target]
            if masked:argv+=["--mask",fixture/("test_ld.h5" if tag=="all-ld" else "test.h5"),"--gxg-group","gxg","--ld-group","ld"]
            if model=="native":argv+=["--trace-vectors",st/"mouse-vectors.tsv" if mouse else a.vectors.resolve()]
            else:argv+=["--version","0.0.1" if model=="original001" else "0.0.3","--random-vectors","10","--seed","123",
                        "--blocks","10","--threads","1" if masked or mouse else "3","--r-library",a.r001 if model=="original001" else a.r003,
                        "--chunk-size","25" if tag.startswith("all-") else "1" if tag.endswith("-1") else "3"]
            with (target.parent/(tag+".log")).open("x") as out:
                subprocess.run(argv,stdout=out,stderr=subprocess.STDOUT,check=True,env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})
    with ThreadPoolExecutor(max_workers=3) as executor:list(executor.map(run,MODELS))
    (dest/"jar.sha256").write_text(a.jar_sha256+"\n")

if __name__=="__main__":
    main()
