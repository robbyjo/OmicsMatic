#!/usr/bin/env python3
"""Run a command with the official release image and the invoking user's access."""
import json
import os
from pathlib import Path
import sys

def main():
    runtime=Path(__file__).resolve().parents[1]
    root=runtime/"image/rootfs"
    support=runtime/"support"
    if len(sys.argv)<2: raise SystemExit("Usage: exec COMMAND [ARG ...]")
    local=os.environ.copy()
    local["LD_LIBRARY_PATH"]=str(support/"lib")
    local["PROOT_TMP_DIR"]=os.environ.get("TMPDIR","/tmp")
    guest=dict(x.split("=",1) for x in json.loads((runtime/"OCI.json").read_text())["environment"])
    for name in ("HOME","USER","LOGNAME","LANG","LC_ALL","TMPDIR","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MALLOC_ARENA_MAX","R_MAX_NUM_DLLS"):
        if name in local: guest[name]=local[name]
    dirs=[p for p in os.environ.get("PATH","").split(os.pathsep) if p and Path(p).is_absolute() and (Path(p)/"create_non_overlapping_amplicon_groups.R").is_file()]
    if os.environ.get("AMPLICONSEQ_SOURCE_BIN"): dirs.insert(0,os.environ["AMPLICONSEQ_SOURCE_BIN"])
    guest["PATH"]=":".join([*dict.fromkeys(dirs),guest["PATH"]])
    cwd=Path.cwd()
    mounts={Path("/dev"),Path("/proc"),Path("/sys"),Path("/home"),Path("/tmp"),Path("/var/tmp"),cwd}
    for arg in sys.argv[2:]:
        p=Path(arg)
        if p.is_absolute() and (p.exists() or p.parent.is_dir()) and p!=Path("/"): mounts.add(p if p.exists() else p.parent)
    for p in cwd.iterdir():
        if p.is_symlink() and p.exists():mounts.add(p.resolve().parent)
    command=[str(support/"proot"),"-r",str(root),"-w",str(cwd)]
    for m in sorted(mounts,key=lambda p:(len(p.parts),str(p))):
        if m.exists() and m!=Path("/"):command.extend(["-b",str(m)])
    command.extend(["-b","/etc/hosts:/etc/hosts","/usr/bin/env","-i",*(f"{k}={v}" for k,v in guest.items()),*sys.argv[1:]])
    os.execve(command[0],command,local)

if __name__=="__main__":main()
