#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Install or check an exact dupRadar/Rsubread pair in a private R library."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request

RELEASES = {
    "1.44.0": ("3.24", [
        ("Rsubread", "2.28.0", 13625199, "687979358d8e95db5372928451eccacb2f9b6c34d40b4138546b4ffba7f7a183"),
        ("dupRadar", "1.44.0", 4342068, "729e134464fc52fb8112c45baffb92cd32e7a6d68a28a517fe00f5592b1b0508")]),
    "1.36.0": ("3.20", [
        ("Rsubread", "2.20.0", 13563606, "2323ba70f3eaa34313bfe67d3c516b2b531b32137b0cdb7cedce540d46dff7d8"),
        ("dupRadar", "1.36.0", 4343342, "162ae8e98f0eb492d0276a642e4d0877e832fed6a8073c115bba0b4ef820975f")]),
}
PROBE = """a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
for(i in seq(2,length(a),2)) {
  stopifnot(requireNamespace(a[i],quietly=TRUE))
  stopifnot(normalizePath(dirname(find.package(a[i])))==normalizePath(a[1]))
  stopifnot(as.character(packageVersion(a[i]))==a[i+1])
  cat(a[i],a[i+1],"\\n")
}
stopifnot(requireNamespace("KernSmooth",quietly=TRUE))
"""

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--prefix", type=Path, help="Create this new directory")
    action.add_argument("--check", type=Path, help="Verify an existing private library")
    parser.add_argument("--version", choices=RELEASES, default="1.44.0")
    parser.add_argument("--rscript", default="Rscript")
    src = parser.add_mutually_exclusive_group()
    src.add_argument("--archives", type=Path, help="Local directory with both pinned source archives")
    src.add_argument("--allow-download", action="store_true")
    a = parser.parse_args()
    release, packages = RELEASES[a.version]
    rscript = shutil.which(a.rscript)
    if not rscript:
        raise ValueError("Supply the Rscript executable using --rscript")
    def check(library):
        if not library.is_dir():
            raise ValueError("The selected private R library does not exist")
        subprocess.run([rscript, "--vanilla", "-e", PROBE, str(library),
                        *[part for pkg in packages for part in pkg[:2]]], check=True)
    if a.check:
        check(a.check.resolve())
        return
    prefix = a.prefix.resolve()
    if prefix.exists():
        raise ValueError("Choose a new --prefix")
    if not a.allow_download and a.archives is None:
        raise ValueError("Supply --archives DIR for offline installation or explicitly allow downloads")
    if not sys.platform.startswith("linux"):
        raise ValueError("The original source installation was qualified on Linux; check an existing library with --check")
    prefix.parent.mkdir(parents=True, exist_ok=True)
    r = subprocess.check_output([rscript, "--vanilla", "-e", 'cat(file.path(R.home("bin"),"R"))'], text=True).strip()
    with tempfile.TemporaryDirectory(prefix=".dupradar-", dir=prefix.parent) as temp:
        private = Path(temp)
        library = private/"library"
        library.mkdir()
        for pkg, ver, size, digest in packages:
            name = f"{pkg}_{ver}.tar.gz"
            if a.archives:
                archive = a.archives.resolve()/name
            else:
                url = f"https://bioconductor.posit.co/packages/{release}/bioc/src/contrib/{name}"
                archive = private/name
                with urllib.request.urlopen(url, timeout=100) as inp, archive.open("xb") as out:
                    for block in iter(lambda: inp.read(1048576), b""):
                        if out.tell() + len(block) > size:
                            raise ValueError(f"{name} exceeds the recorded release length")
                        out.write(block)
            if archive.stat().st_size != size or hashlib.sha256(archive.read_bytes()).hexdigest()!=digest:
                raise ValueError(f"{name} does not match its release size/SHA-256")
            subprocess.run([r, "CMD", "INSTALL", "--library="+str(library), str(archive)],
                           env={**os.environ, "R_LIBS_USER":str(library)}, check=True)
        check(library)
        os.rename(library, prefix)
    print("Use --r-library", prefix, "--version", a.version)

if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f"SKIP3. {exc}. Supply R, KernSmooth, R build headers and the C/C++ toolchain, or use an existing matched library. See docs/literature/dupradar/ORIGINAL.md.", file=sys.stderr)
        sys.exit(3)
