"""Qualify all three original CellProfiler runtimes and the packaged Java commands in fresh Linux scratch."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from original_headless import packaged, run, check_image
from original_measurements import compare

HERE=Path(__file__).resolve().parent
EDITION=("4.2.4","4.2.5","4.2.6")


def guest(prefix,work,script,args):
    home=work/"home"
    tmp=work/"temp"
    home.mkdir(exist_ok=True);tmp.mkdir(exist_ok=True)
    guest_env=json.loads((prefix/"guest-environment.json").read_bytes())
    guest_env += ["HOME="+str(home),"TMPDIR="+str(tmp),"OPENBLAS_NUM_THREADS=1","OMP_NUM_THREADS=1"]
    env=dict(os.environ,LD_LIBRARY_PATH=str(prefix/"support/usr/lib/x86_64-linux-gnu"),PROOT_TMP_DIR=str(tmp))
    cmd=[str(prefix/"support/usr/bin/proot"),"-r",str(prefix/"image/rootfs"),"-w",str(work)]
    for p in sorted({"/dev","/proc","/tmp","/home",str(work),str(HERE)},key=len):
        cmd += ["-b",p]
    cmd += ["/usr/bin/env","-i",*guest_env,"/opt/venv/bin/python","-B",str(HERE/script),*map(str,args)]
    subprocess.run(cmd,env=env,check=True)


def validate(root,work,jar):
    if any(part.startswith(".") for part in work.resolve().parts):
        raise ValueError("The upstream Images module excludes hidden input directories; choose visible scratch")
    work.mkdir(parents=True,exist_ok=False)
    for name in ("home","temp"): (work/name).mkdir()
    os.environ.update(HOME=str(work/"home"),TMPDIR=str(work/"temp"),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    images=work/"images"
    guest(root/"4.2.5",work,"original_measurements.py",["inputs","--inputs",images])
    single=work/"single-image";single.mkdir()
    shutil.copyfile(images/"u8.tif",single/"mouse-signal.tif")
    source=[]
    direct={}
    for version in EDITION:
        prefix=root/version
        folder=work/version;folder.mkdir()
        ref=folder/"original-measurements";source.append(ref)
        guest(prefix,work,"original_measurements.py",["original","--inputs",images,"--out",ref])
        project=folder/"source.cppipe"
        out=folder/"absolute-path";out.mkdir()
        guest(prefix,work,"original_headless.py",["pipeline","--project",project,"--external-dir",out])
        run(project,single,prefix/"bin/cellprofiler",folder/"direct")
        direct[version]={"done":(folder/"direct/done").read_text().strip(),
                         **check_image(single/"mouse-signal.tif",out/"measured-signal.tiff")}
    compare(images,source,jar,work/"numeric")
    adapters={}
    for version in EDITION:
        folder=work/version
        packaged(folder/"source.cppipe",single,folder/"absolute-path/measured-signal.tiff",root/version/"bin/cellprofiler",
                 jar,folder/"headless",version)
        adapters[version]=json.loads((folder/"headless/HEADLESS-COMPARISON.json").read_bytes())
    headless={"jar_sha256":adapters["4.2.5"]["jar_sha256"],"original_headless_runs":direct,"packaged_headless_runs":adapters}
    (work/"HEADLESS-COMPARISON.json").write_text(json.dumps(headless,indent=2)+"\n")
    result=json.loads((work/"numeric/ORIGINAL-COMPARISON.json").read_bytes())
    result["headless"]=headless
    (work/"ORIGINAL-COMPARISON.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["root","out","jar"]:p.add_argument("--"+key,required=True,type=Path)
    a=p.parse_args()
    validate(a.root.expanduser().resolve(),a.out.expanduser().resolve(),a.jar.expanduser().resolve())
