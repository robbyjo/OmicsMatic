"""Run both original GSA model presets with the release's full, default Adam schedule."""
import argparse
from pathlib import Path
from original_run import invoke, RUNTIME


def run(toy, original, work, runtime, jar):
    work.mkdir(parents=True,exist_ok=False)
    direct=jar is None
    chrbase=toy/"g1000_eur_hm3_chr@"
    common=["--bim-file",str(chrbase)+".bim","--annot-file",str(chrbase)+".annot.gz",
            "--chr2use","21-22","--threads","1","--hardprune-r2","0.6","--seed","1000","--exclude-ranges","MHC",
            "--trait1-file",original/"trait1.chr@.sumstats.gz","--loadlib-file",original/"reference.chr@.bin"]
    for mode in ["baseline","full"]:
        flags=["--go-file",toy/("go-file-baseline.csv" if mode=="baseline" else "go-file-gene.csv")]
        if mode=="full":
            baseline=work/"baseline.json" if direct else work/"baseline/original/model.json"
            flags+=["--load-params-file",baseline,"--go-file-test",toy/"go-file-geneset.csv"]
        driver=([runtime/"bin/python",runtime/"precimed/mixer.py","plsa","--lib",runtime/"lib/libbgmg.so",
                 "--use-complete-tag-indices","--gsa-"+("base" if mode=="baseline" else "full")] if direct else
                ["java","-jar",jar,"gsa-mixer",mode,"--runtime-dir",runtime])
        invoke(driver+common+flags+["--out",work/mode],work,mode)
    (work/"COMPLETE").touch()


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--toy",required=True,type=Path)
    ap.add_argument("--original",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--runtime",type=Path,default=RUNTIME)
    ap.add_argument("--jar",type=Path)
    a=ap.parse_args()
    run(a.toy.resolve(strict=True),a.original.resolve(strict=True),a.out.absolute(),a.runtime.resolve(strict=True),
        a.jar.resolve(strict=True) if a.jar else None)
