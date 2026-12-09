"""Render each of the eight released P175 matrices using both packaged LDheatmap operations."""
import argparse
import json
import subprocess
from pathlib import Path


def main(args):
    args.out.mkdir(mode=0o700)
    source=json.loads((args.controls/"STUDY-MATRICES.json").read_bytes())
    for name in source["profiles"]:
        folder=args.out/name
        folder.mkdir()
        matrix=args.refs/(name+".csv")
        positions=args.controls/name/"positions.tsv"
        common=["--matrix",str(matrix.resolve()),"--positions",str(positions.resolve()),"--measure","r2",
                "--colors",str((args.controls/"palette.txt").resolve()),"--flip","true"]
        for mode,extra in [("plot",[]),("original",["--library",str(args.library.resolve()),"--rscript",args.rscript])]:
            with (folder/(mode+".log")).open("xb") as log:
                subprocess.run([args.java,"-Xmx2g","-jar",str(args.jar.resolve()),"ldheatmap",mode,
                                *common,*extra,"--out",str((folder/mode).resolve())],stdout=log,
                               stderr=subprocess.STDOUT,check=True,cwd=folder)
        print("Completed both renderers on",name,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ["refs","controls","out","library","jar"]:
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    main(parser.parse_args())
