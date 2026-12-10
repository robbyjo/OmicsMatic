#!/usr/bin/env python3
"""Build the pinned, unmodified NCBI BAMscale source under a new private prefix."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

PIN = "faf0bf4af6804f2332c7c1fc58a291faa383bfc8"
SHA = "788c57fac3bb0317cb3aafe3b9a19864dfc826e404df32baa6c3f5253d893bbc"
URL = "https://codeload.github.com/ncbi/BAMscale/tar.gz/" + PIN

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def build(args):
    if sys.platform != "linux":
        raise RuntimeError("Use Linux with a C compiler, HTSlib, libBigWig, zlib, libcurl, bzip2 and xz development libraries.")
    prefix = args.prefix.absolute()
    if prefix.exists():
        raise ValueError("Choose a new prefix.")
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=prefix.parent) as temp:
        temp = Path(temp)
        archive = args.archive
        if archive is None:
            archive = temp / "source.tar.gz"
            with urllib.request.urlopen(URL, timeout=90) as response, archive.open("wb") as f:
                shutil.copyfileobj(response, f)
        if sha(archive) != SHA:
            raise ValueError("Source hash differs from the verified v0.0.9 archive.")
        with tarfile.open(archive) as tf:
            tf.extractall(temp, filter="data")
        source = temp / ("BAMscale-" + PIN)
        target = temp / "install"
        target.mkdir()
        cmd = [os.getenv("CC", "cc"), "-O2", "-I" + str(source / "includes")]
        links = ["-lBigWig", "-lhts", "-lz", "-lm", "-lbz2", "-llzma", "-lcurl", "-ldl", "-lpthread"]
        if args.ubuntu_private_deps:
            package_dir = temp / "packages"
            package_dir.mkdir()
            subprocess.run(["apt-get", "download", "libhts-dev", "libbigwig-dev", "libbigwig0t64"], cwd=package_dir, check=True)
            dep = temp / "deps"
            for item in sorted(package_dir.glob("*.deb")):
                subprocess.run(["dpkg-deb", "-x", str(item), str(dep)], check=True)
            triplet = subprocess.check_output(["gcc", "-print-multiarch"], text=True).strip()
            lib = dep / "usr/lib" / triplet
            runtime = target / "lib"
            runtime.mkdir()
            bigwig = (lib / "libBigWig.so.0").resolve(strict=True)
            shutil.copyfile(bigwig, runtime / "libBigWig.so.0")
            cmd += ["-I" + str(dep / "usr/include"), "-L" + str(lib), "-Wl,-rpath,$ORIGIN/lib"]
            links[1] = "-l:libhts.so.3"
        binary = target / "BAMscale"
        cmd += sorted(str(p) for p in (source / "src").glob("*.c")) + ["-o", str(binary)] + links
        subprocess.run(cmd, check=True)
        run = subprocess.run([str(binary)], capture_output=True, text=True, check=True)
        if "Version: v0.0.9" not in (run.stdout + run.stderr).splitlines():
            raise ValueError("The top-level release banner does not report v0.0.9.")
        receipt = {"release":"v0.0.9","commit":PIN,"source_sha256":SHA,
                   "binary_sha256":sha(binary),"ubuntu_private_deps":args.ubuntu_private_deps}
        (target / "source.json").write_text(json.dumps(receipt,indent=2)+"\n")
        target.rename(prefix)
    print(prefix / "BAMscale")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix",required=True,type=Path)
    parser.add_argument("--archive",type=Path,help="Verified local source archive; omit to download the pinned revision.")
    parser.add_argument("--ubuntu-private-deps",action="store_true",help="Extract Ubuntu 24.04 headers/libBigWig privately; needs system libhts.so.3.")
    try:
        build(parser.parse_args())
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as e:
        sys.exit("BAMscale installation failed. Check the selected compiler and library packages; supply a verified v0.0.9 Linux executable with --bamscale if install is unavailable. "+str(e))
