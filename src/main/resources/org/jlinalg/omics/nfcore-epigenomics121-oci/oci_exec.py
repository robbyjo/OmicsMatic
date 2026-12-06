#!/usr/bin/python3
"""Run one original nf-core release command inside its qualified user-space image."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage: bin/exec COMMAND [ARG ...]")
    prefix = Path(__file__).resolve().parents[1]
    guest = prefix / "image/rootfs"
    variables = dict(item.split("=", 1) for item in json.loads((prefix / "guest-environment.json").read_bytes()))
    conda = Path(variables["PATH"].split(":", 1)[0]).parent
    for name in ("HOME", "USER", "LOGNAME", "TMPDIR", "TEMP", "TMP", "PYTHONNOUSERSITE", "R_PROFILE_USER",
                 "R_ENVIRON_USER", "NXF_TASK_WORKDIR", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS", "MPLCONFIGDIR", "XDG_CACHE_HOME", "TZ"):
        if name in os.environ:
            variables[name] = os.environ[name]
    # Python helpers in this read-only release predate modern .pyc conventions.
    variables["PYTHONDONTWRITEBYTECODE"] = "1"
    helper_dirs = []
    for value in os.environ.get("PATH", "").split(os.pathsep):
        place = Path(value)
        if place.is_absolute() and (place / "check_design.py").is_file() and (place / "gtf2bed").is_file():
            helper_dirs.append(place)
    if helper_dirs:
        variables["PATH"] = ":".join([*(str(p) for p in helper_dirs), variables["PATH"]])
    cwd = Path.cwd()
    scratch = Path(variables.get("TMPDIR", "/tmp")).resolve()
    binds = {Path("/dev"), Path("/proc"), Path("/sys"), Path("/home"), Path("/tmp"), Path("/var/tmp"), cwd, scratch, *helper_dirs}
    # Nextflow stages primary inputs and reference directories as symbolic links in its task working directory.
    for file in cwd.iterdir():
        if file.is_symlink():
            target = file.resolve()
            if target.exists():
                binds.add(target if target.is_dir() else target.parent)
    for arg in sys.argv[2:]:
        p = Path(arg)
        if p.is_absolute() and p != Path("/") and (p.exists() or p.parent.is_dir()):
            binds.add(p if p.exists() else p.parent)
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = str(prefix / "support/usr/lib/x86_64-linux-gnu")
    env["PROOT_TMP_DIR"] = str(scratch)
    proot = str(prefix / "support/usr/bin/proot")
    argv = [proot, "-r", str(guest), "-w", str(cwd)]
    for place in sorted(binds, key=lambda p: (len(p.parts), str(p))):
        if place != Path("/") and place.exists():
            argv.extend(["-b", str(place)])
    # Fontconfig generates a random UUID beside the font plus a name-dependent cache.
    # Give the original library a private writable copy at the same guest paths.
    with tempfile.TemporaryDirectory(prefix="nfcore-epigenomics-fonts-", dir=scratch) as temp:
        # OCI managers normally provide /etc/hosts. PSOCK workers require local loopback name resolution.
        hosts = Path(temp) / "hosts"
        hosts.write_text("127.0.0.1 localhost\n::1 localhost ip6-localhost ip6-loopback\n")
        argv.extend(["-b", f"{hosts}:/etc/hosts"])
        for name in ("fonts", "var/cache/fontconfig"):
            guest_path = conda / name
            source = guest.joinpath(*guest_path.parts[1:])
            target = Path(temp) / name
            shutil.copytree(source, target, symlinks=True)
            argv.extend(["-b", f"{target}:{guest_path}"])
        argv.extend(["/usr/bin/env", "-i", *(f"{k}={v}" for k, v in variables.items()), *sys.argv[1:]])
        raise SystemExit(subprocess.call(argv, env=env))


if __name__ == "__main__":
    main()
