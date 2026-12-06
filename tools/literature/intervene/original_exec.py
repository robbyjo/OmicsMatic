#!/usr/bin/python3
"""Launch the preserved Intervene Biocontainer on a compatible Linux x86-64 host."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    prefix = Path(__file__).resolve().parents[1]
    cwd = Path.cwd().resolve()
    name = Path(sys.argv[0]).name
    source = prefix / "source"
    if name == "intervene-tag":
        args = ["python", str(source / "intervene/intervene"), *sys.argv[1:]]
    else:
        args = ["intervene", *sys.argv[1:]] if name == "intervene" else sys.argv[1:]
    if not args:
        raise SystemExit("Specify the original program and its arguments")
    support = prefix / "support"
    env = {**os.environ, "LD_LIBRARY_PATH": str(support)}
    with tempfile.TemporaryDirectory(prefix="intervene-065-") as temp:
        env["PROOT_TMP_DIR"] = temp
        cmd = [str(support / "proot"), "-r", str(prefix / "image/rootfs"), "-w", str(cwd)]
        binds = {Path("/dev"), Path("/proc"), Path("/tmp"), Path("/home"), cwd, Path(temp)}
        for arg in args[1:]:
            path = Path(arg)
            if path.is_absolute() and path != Path("/") and path.parent.is_dir():
                binds.add(path if path.is_dir() else path.parent)
        for p in sorted(binds, key=str):
            cmd.extend(["-b", str(p)])
        cmd.extend(["/usr/bin/env", "-i"])
        if name == "intervene-tag":
            cmd.append("PYTHONPATH=" + str(source))
        cmd.extend([ "PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin",
                    "LC_ALL=C", "PYTHONDONTWRITEBYTECODE=1", "MPLBACKEND=Agg", "OMP_NUM_THREADS=1",
                    "OPENBLAS_NUM_THREADS=1", "HOME=" + temp, "TMPDIR=" + temp, "MPLCONFIGDIR=" + temp, *args])
        raise SystemExit(subprocess.call(cmd, env=env))


if __name__ == "__main__":
    main()
