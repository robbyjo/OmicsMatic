"""Run the literal vendor PE-Q40 workflow up to and including the original count program."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess

SOURCE = "2e7efc1b0c87b55b1ffe073a94cb9d2467d876af92fc4db07cebd62c20e70590"


def direct(refs,index,annotation,runtime,work,threads):
    source=refs/"Scripts/stereoPipeline_v7.0.sh"
    if hashlib.sha256(source.read_bytes()).hexdigest()!=SOURCE:
        raise ValueError("Unexpected vendor pipeline script")
    name="C02533C1"
    public=refs/"kidney"
    executable=runtime/"bin/exec"
    if not executable.is_file():raise FileNotFoundError(executable)
    work.mkdir(parents=True,exist_ok=False)
    for directory in ("bin","tmp","results"):(work/directory).mkdir()
    iface=work/"bin/singularity"
    iface.write_text("#!/bin/sh\n[ \"$1\" = exec ] || exit 2\nshift 2\nexec "+
                     shlex.quote(str(executable))+" \"$@\"\n")
    iface.chmod(0o755)
    upstream=source.read_text()
    boundary="# Run SAW register to stitch"
    if upstream.count(boundary)!=1:raise ValueError("Unknown source stage boundary")
    snippet=work/"unmodified-through-count.sh"
    snippet.write_text(upstream.split(boundary)[0])
    coords=[str(public),str(index),str(annotation.parent),str(work)]
    options=["-splitCount","1","-maskFile",public/(name+".barcodeToPos.h5"),
             "-fq1",public/"V350195543_L01.first-200000.R1.fq.gz",
             "-fq2",public/"V350195543_L01.first-200000.R2.fq.gz",
             "-refIndex",index,"-speciesName","mouse","-tissueType","kidney",
             "-annotationFile",annotation,"-outDir",work/"results","-doCellBin","N",
             "-rRNAremove","N","-threads",str(threads),"-sif","official-saw-07.0.1"]
    env={**os.environ,"SAW_TMPDIR":str(work/"tmp"),"SAW_BIND_PATHS":json.dumps(coords),
         "OMP_NUM_THREADS":str(threads),"PATH":str(work/"bin")+os.pathsep+os.environ["PATH"]}
    with (work/"direct.log").open("xb") as log:
        result=subprocess.run(["bash",snippet,*options],env=env,cwd=work,stdout=log,stderr=subprocess.STDOUT)
    (work/"exit.txt").write_text(str(result.returncode)+"\n")
    result.check_returncode()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("refs","index","annotation","runtime","work"):
        parser.add_argument("--"+name,type=lambda x:Path(x).resolve(),required=True)
    parser.add_argument("--threads",type=int,default=8)
    direct(**vars(parser.parse_args()))
