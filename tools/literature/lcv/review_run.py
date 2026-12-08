"""Run original R and packaged Java on prepared real lipid/CAD genome-wide summaries."""
import argparse
from pathlib import Path
import subprocess


def run(root, jar, source, outdir, rscript):
    scripts = Path(__file__).resolve().parent
    lipids = ["ldl", "hdl", "tg"]
    names = [x+"-cad" for x in lipids] + ["cad-"+x for x in lipids]
    names += ["ldl-cad-maf05", "ldl-cad-no-mhc", "ldl-cad-default", "ldl-cad-deposited"]
    if source:
        (root/"original").mkdir(exist_ok=True)
    if jar:
        (root/outdir).mkdir(exist_ok=True)
    for name in names:
        threshold = "2147483647" if name.endswith("-default") else "30"
        panel = root/"prepared"/(("ldl-cad" if name.endswith("-default") else name)+".tsv.gz")
        if source:
            subprocess.run([rscript,scripts/"review_original.R",panel,source,threshold,root/"original"/(name+".tsv")],check=True)
        if jar:
            subprocess.run(["java","-Xmx2g","-jar",jar,"lcv","fit","--input",panel,"--blocks","100",
                            "--sig-threshold",threshold,"--out",root/outdir/name],check=True)
    if jar:
        for encoding in ("plain","quoted"):
            data=root/("intake" if encoding=="plain" else "intake-quoted")
            for mode in ("raw","cause"):
                second = "vanderHarst_cad"+("-cause" if mode=="cause" else "")+".tsv.gz"
                subprocess.run(["java","-Xmx3g","-jar",jar,"lcv","harmonize","--ld",data/"ld.tsv.gz",
                                "--trait1",data/"glg_ldl.tsv.gz","--trait2",data/second,
                                "--out",root/outdir/f"harmonize-{mode}-{encoding}"],check=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path);parser.add_argument("--jar",type=Path);parser.add_argument("--source",type=Path)
    parser.add_argument("--outdir",default="final");parser.add_argument("--rscript",default="Rscript");args=parser.parse_args()
    if not args.jar and not args.source:
        parser.error("Provide --source, --jar, or both")
    run(args.root.resolve(),args.jar.resolve() if args.jar else None,args.source.resolve() if args.source else None,args.outdir,args.rscript)
