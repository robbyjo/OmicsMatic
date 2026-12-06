#!/usr/bin/env python3
"""Run a verified original WARP task image with unprivileged PRoot for Cromwell's shared-filesystem backend."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    if len(sys.argv)!=6:
        raise SystemExit("Usage: original_guest.py IMAGE HOST_CALL_ROOT CONTAINER_CALL_ROOT CONTAINER_SCRIPT SHELL")
    image,host,guest,script,shell=sys.argv[1:]
    root=Path(__file__).resolve().parent
    config=json.loads((root/"backend.json").read_text())
    pool=Path(config["images"])
    images=json.loads((pool/"IMAGES.json").read_text())
    if image not in images:
        raise SystemExit("Missing qualified WARP image "+image+". Restore this exact declared image before rerunning.")
    row=images[image]
    destination=Path(guest)
    if not destination.is_absolute() or not Path(script).is_relative_to(destination):
        raise SystemExit("Unexpected Cromwell call-directory mapping")
    host=Path(host).resolve(strict=True)
    fs=pool/row["key"]/"image/rootfs"
    support=Path(config["support"])
    env=dict(os.environ,LD_LIBRARY_PATH=str(support/"usr/lib/x86_64-linux-gnu"))
    m=8000 if row["key"]=="gatk" else 7680
    with tempfile.TemporaryDirectory(prefix="warp-guest-") as scratch:
        sd=Path(scratch)
        mem=sd/"meminfo"
        fixed=[]
        for ln in Path("/proc/meminfo").read_text().splitlines():
            field=ln.split(":")[0]
            if field in ("MemTotal","MemFree","MemAvailable"):ln=f"{field}: {m*1024} kB"
            fixed.append(ln)
        mem.write_text("\n".join(fixed)+"\n")
        tmpdir=sd/"tmp";tmpdir.mkdir()
        env["PROOT_TMP_DIR"]=str(tmpdir)
        vars=dict(x.split("=",1) for x in row["environment"])
        vars.update(HOME="/tmp",TMPDIR="/tmp",OMP_NUM_THREADS="2",OPENBLAS_NUM_THREADS="1",LC_ALL="C")
        cores=sorted(os.sched_getaffinity(0));os.sched_setaffinity(0,cores[:min(2,len(cores))])
        cmd=[str(support/"usr/bin/proot"),"-r",str(fs),"-w",guest,"-b","/dev","-b","/proc","-b","/sys","-b",str(mem)+":/proc/meminfo",
             "-b",str(tmpdir)+":/tmp","-b",str(host)+":"+guest,"/usr/bin/env","-i",*(k+"="+v for k,v in vars.items()),shell,script]
        raise SystemExit(subprocess.call(cmd,env=env))


if __name__=="__main__":main()
