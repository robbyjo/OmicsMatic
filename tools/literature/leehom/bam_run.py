"""Run pinned leeHom BAM drivers and the packaged native workflow on the same measured panels."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

FORWARD="AGATCGGAAGAGCACACGTCTGAACTCCAG"
REVERSE="GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG"
PROFILES = {
    "altai": ("source","single","upstream",True,False,False,False),
    "shimao-revision": ("shimao","multi","upstream",True,False,False,False),
    "retained-single": ("source","single","single",False,True,False,False),
    "reversed-tags": ("source","single","reversed",True,True,False,False),
    "multi-reversed-tags": ("shimao","multi","reversed",True,True,False,False),
    "failed-keys": ("source","single","reversed",True,False,False,True),
    "mapped-pairs": ("source","single","mapped",True,True,True,False),
}
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def source_input(root,stage,panel):
    if panel=="upstream":return root/"references"/"rawAncientDNA.bam"
    return stage/"input"/(panel+".bam")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=["direct","native"])
    parser.add_argument("original_root",type=Path)
    parser.add_argument("stage",type=Path)
    parser.add_argument("--jar",type=Path)
    parser.add_argument("--only",choices=PROFILES)
    parser.add_argument("--output",default="native")
    args=parser.parse_args()
    root,stage=args.original_root.resolve(),args.stage.resolve()
    if args.mode=="native" and not args.jar:parser.error("native runs require --jar")
    for name,profile in PROFILES.items():
        if args.only and name!=args.only:continue
        tree,driver,panel,ancient,keep,aligned,keys=profile
        inp=source_input(root,stage,panel)
        destination=stage/("direct" if args.mode=="direct" else args.output)/name
        destination.parent.mkdir(exist_ok=True)
        if destination.exists():raise FileExistsError(destination)
        env=dict(os.environ)
        if args.mode=="direct":
            destination.mkdir()
            binary=root/"runtime"/tree/"src"/("leeHomMulti" if driver=="multi" else "leeHom")
            cmd=[str(binary),"-f",FORWARD]
            if driver=="multi":cmd+=["-t","1"]
            if ancient:cmd+=["--ancientdna","-s",REVERSE]
            if keep:cmd+=["--keepOrig"]
            if aligned:cmd+=["--aligned"]
            if keys:cmd+=["-k","GGG,CCC"]
            cmd+=["--log",str(destination/"summary.txt"),"-o",str(destination/"reads.bam"),str(inp)]
            env.update(TZ="UTC",FAKETIME="2000-01-01 00:00:00",FAKETIME_DONT_FAKE_MONOTONIC="1",
                LD_PRELOAD=str(root/"runtime/fixed-clock/payload/usr/lib/x86_64-linux-gnu/faketime/libfaketime.so.1"))
        else:
            binary=args.jar.resolve()
            cmd=["java","-Xmx2g","-jar",str(binary),"leehom","process","--bam",str(inp),
                 "--revision","fa36f20" if tree=="shimao" else "1.1.5","--driver",driver,
                 "--adapter-forward",FORWARD,"--seed","0","--out",str(destination)]
            if ancient:cmd+=["--ancient-dna","true","--adapter-reverse",REVERSE]
            if keep:cmd+=["--keep-original","true"]
            if aligned:cmd+=["--allow-aligned","true"]
            if keys:cmd+=["--key1","GGG","--key2","CCC"]
            if ancient and not keys:cmd+=["--min-overlap","11","--min-length","30"]
        before=sha(inp)
        with (destination.parent/(name+".run.log")).open("xb") as log:
            result=subprocess.run(cmd,cwd=stage,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=600)
        if result.returncode:raise RuntimeError(f"{name} {args.mode} failed (status {result.returncode}); inspect private run log")
        after=sha(inp)
        if before!=after:raise ValueError(f"{name} input changed")
        (destination/"identity.json").write_text(json.dumps({"input_sha256_before":before,
            "input_sha256_after":after,"binary_sha256":sha(binary),"driver":driver,
            "upstream_directory":tree},indent=2)+"\n")
        print(args.mode,name,flush=True)
if __name__=="__main__":main()
