"""Run a P046 mixed-model replay, native PC summaries and recorded distGenes plot conventions."""
import argparse,subprocess,hashlib
from pathlib import Path

def run(stage,jar,lib,condition,out):
    out.mkdir()
    cmd=["java","-Xmx4g","-jar",str(jar),"scdist"]
    def invoke(name,tail):
        with (out/(name+".log")).open("xb") as f:
            subprocess.run(cmd+tail+["--out",str(out/name)],check=True,stdout=f,stderr=subprocess.STDOUT)
    fit=out/"original"
    invoke("original",["fit-original","--expression-rds",str(stage/(condition+"-sct.rds")),"--metadata",str(stage/(condition+"-meta.tsv")),
        "--condition","Condition","--clusters","class","--covariates","Batch","--categorical","Batch","--random-effects","orig.ident",
        "--reference","Ctrl","--pcs","20","--min-cells","20","--seed","1","--export-loadings","true","--r-library",str(lib)])
    invoke("native",["summarize-pcs","--components",str(fit/"components.tsv"),"--loadings",str(fit/"loadings.tsv"),"--seed","2026"])
    for cluster in (["RG","AC"] if condition=="sh4" else ["RG","AC","IPC-eN","eN"]):
        for n in (3,5):
            args=["dist-genes","--genes",str(fit/"genes.tsv"),"--cluster",cluster,"--second-level",condition]
            if n==3:args.extend(["--num-genes","3"])
            invoke("plot-"+cluster+"-"+str(n),args)

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for p in ("stage","jar","r-library","out"):cli.add_argument("--"+p,type=Path,required=True)
    cli.add_argument("--condition",choices=["sh4","sh7"],required=True)
    a=cli.parse_args()
    run(a.stage.resolve(),a.jar.resolve(strict=True),a.r_library.resolve(strict=True),a.condition,a.out.resolve())
