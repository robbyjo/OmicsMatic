#!/usr/bin/env python3
"""Run an original SAW image command with the calling user's filesystem permissions."""
import json
import os
from pathlib import Path
import sys


def main():
    if len(sys.argv)<2:
        raise SystemExit("Usage: exec PROGRAM [ARG ...]")
    runtime=Path(__file__).resolve().parents[1]
    root=runtime/"image/rootfs"
    config=json.loads((runtime/"OCI.json").read_text())
    env=dict(x.split("=",1) for x in config["environment"])
    cwd=Path.cwd().resolve()
    temporary=Path(os.environ.get("SAW_TMPDIR",cwd/".saw-temp")).resolve()
    temporary.mkdir(parents=True,exist_ok=True)
    env.update({"HOME":str(temporary),"TMPDIR":str(temporary),"HDF5_USE_FILE_LOCKING":"FALSE",
        "NUMBA_CACHE_DIR":str(temporary),"MPLCONFIGDIR":str(temporary),"PYTHONDONTWRITEBYTECODE":"1"})
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
        if k in os.environ:env[k]=os.environ[k]
    mounts={cwd,temporary}
    for arg in [*sys.argv[2:],*json.loads(os.environ.get("SAW_BIND_PATHS","[]"))]:
        path=Path(arg)
        if path.is_absolute() and path.parts[1:2] not in (("bin",), ("sbin",), ("lib",), ("lib64",), ("usr",), ("opt",), ("etc",)):
            resolved=path.resolve()
            if resolved.is_dir():mounts.add(resolved)
            elif resolved.is_file():mounts.add(resolved.parent)
            elif resolved.parent.is_dir():mounts.add(resolved.parent)
    hosts={"/dev","/proc","/sys"}
    args=[str(runtime/"support/proot"),"-r",str(root),"-w",str(cwd)]
    for m in sorted(hosts):args+=["-b",m]
    args+=["-b",str(temporary)+":/tmp"]
    for m in sorted(mounts,key=lambda p:(len(p.parts),str(p))):
        if m not in (Path("/"),Path("/tmp")):args+=["-b",str(m)]
    args+=["/usr/bin/env","-i",*(k+"="+v for k,v in env.items()),*sys.argv[1:]]
    host_env={**os.environ,"PROOT_TMP_DIR":str(temporary)}
    os.execve(args[0],args,host_env)


if __name__=="__main__":
    main()
