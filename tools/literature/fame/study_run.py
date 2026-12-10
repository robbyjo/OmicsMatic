"""Run fresh source and packaged FAME cases on the two authenticated public study/control datasets."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["direct","native","adapter"])
    for n in ("stage","out","binary","clock"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--jar",type=Path);p.add_argument("--jar-sha256");p.add_argument("--jobs",type=int,default=2)
    a=p.parse_args();st=a.stage.resolve();dest=a.out.resolve();binary=a.binary.resolve()
    panel=json.loads((st/"STUDY-PANELS.json").read_bytes());dest.mkdir(parents=True,exist_ok=False)
    if not 1<=a.jobs<=4 or panel["case_count"]!=154:raise ValueError("Unexpected job limit or study panel")
    if a.mode!="direct" and (not a.jar or sha(a.jar)!=a.jar_sha256):raise ValueError("Packaged JAR hash mismatch")
    def run(c,wall=False):
        mouse=c["panel"]=="mouse";folder=st/("mouse" if mouse else "fixture");meta=panel["panels"][c["panel"]]
        prefix=folder/meta["prefix"];pheno=folder/meta["phenotype"];ann=folder/(c["annotation"]+".annot")
        env=dict(os.environ)
        if not wall and a.mode in ("direct","adapter"):
            env.update(TZ="UTC",LD_PRELOAD=str(a.clock.resolve()),FAKETIME_ONLY_CMDS="GENIE_GxG",
                       FAKETIME_DONT_FAKE_MONOTONIC="1",FAKETIME=datetime.fromtimestamp(c["seed"],timezone.utc).strftime("%Y-%m-%d %H:%M:%S"))
        name="actual-clock" if wall else c["name"];path=dest/name
        if a.mode=="direct":
            path.mkdir();argv=[binary,"-g",prefix,"-p",pheno,"-gxgbin",str(c["gxg_bin"]),"-snp",str(c["index"]),
                "-k",str(c["random_vectors"]),"-jn",str(c["jackknife_blocks"]),"-o",path/"raw.txt","-annot",ann]
        else:
            argv=["java","-Xmx3g","-jar",a.jar.resolve(),"fame","fit" if a.mode=="native" else "fit-original",
                  "--bfile",prefix,"--phenotypes",pheno,"--sample-key",meta["sample_key"],"--annotation",ann,
                  "--gxg-bin",str(c["gxg_bin"]),"--variant",c["variant"],"--out",path]
            if a.mode=="native":
                argv+=["--trace-vectors",folder/("probes-"+str(c["seed"])+"-"+str(c["random_vectors"])+".tsv")]
            else:
                argv+=["--binary",binary,"--random-vectors",str(c["random_vectors"]),"--jackknife-blocks",str(c["jackknife_blocks"])]
        with (dest/(name+".log")).open("x") as log:
            subprocess.run(argv,cwd=dest,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:list(ex.map(run,panel["cases"]))
    if a.mode=="direct":
        mouse=next(c for c in panel["cases"] if c["panel"]=="mouse")
        run(mouse,wall=True)
    status=dict(status="PASS",mode=a.mode,clock_controlled_cases=panel["case_count"],authentic_wall_clock_controls=int(a.mode=="direct"),
                binary_sha256=sha(binary),clock_library_sha256=sha(a.clock),jar_sha256=sha(a.jar) if a.jar else None)
    (dest/"run.json").write_text(json.dumps(status,indent=2)+"\n")

if __name__=="__main__":main()
