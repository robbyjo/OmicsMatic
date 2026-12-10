#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the original 1.0.0 Linux x86-64 ataqv and static mkarv viewer without root."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

PIN="0c9571f6fd50cb31482c90e407e6f0b95843b028"
URL="https://github.com/ParkerLab/ataqv/releases/download/1.0.0/ataqv-1.0.0.x86_64.Linux.tar.gz"
ARCHIVE_SHA="9a9467916a66cd9a21341ba6b84534a8b26dfa187262a898ee1633573bda2af2"
LICENSE_SHA="8ceb4b9ee5adedde47b31e975c1d90c73ad27b6b165a1dcd80c7c545eb65b903"


def obtain(provided,url,destination,digest):
    if provided:
        block=provided.read_bytes()
    else:
        request=urllib.request.Request(url,headers={"User-Agent":"OmicsMatic ataqv installer"})
        with urllib.request.urlopen(request,timeout=90) as response:
            block=response.read()
    if hashlib.sha256(block).hexdigest()!=digest:
        raise ValueError(f"SHA-256 mismatch for {destination.name}. Restore the official 1.0.0 file.")
    destination.write_bytes(block)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix",type=Path,required=True,help="New private installation directory")
    parser.add_argument("--archive",type=Path,help="Optional original Linux x86-64 archive")
    parser.add_argument("--license-file",type=Path,help="Optional LICENSE from the exact upstream revision")
    args=parser.parse_args()
    if platform.system()!="Linux" or platform.machine().lower() not in ("x86_64","amd64"):
        raise ValueError("Use an existing Linux x86-64 host for the upstream binary")
    prefix=args.prefix.resolve()
    if prefix.exists():raise ValueError("The destination already exists. Select a new prefix.")
    prefix.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ataqv-install-",dir=prefix.parent) as temp:
        temp=Path(temp)
        archive=temp/"ataqv-1.0.0.tar.gz"
        obtain(args.archive,URL,archive,ARCHIVE_SHA)
        dest=temp/"install"
        dest.mkdir()
        with tarfile.open(archive) as tar:
            for member in tar:
                parts=Path(member.name).parts
                if parts[:1]!=("ataqv-1.0.0",) or ".." in parts or not (member.isdir() or member.isfile()):
                    raise ValueError("Unexpected path or link in official archive")
                target=dest.joinpath(*parts[1:])
                if member.isdir():
                    target.mkdir(parents=True,exist_ok=True)
                    continue
                target.parent.mkdir(parents=True,exist_ok=True)
                with tar.extractfile(member) as src,target.open("xb") as out:
                    shutil.copyfileobj(src,out)
                target.chmod(0o755 if member.mode&0o111 else 0o644)
        obtain(args.license_file,f"https://raw.githubusercontent.com/ParkerLab/ataqv/{PIN}/LICENSE",dest/"LICENSE",LICENSE_SHA)
        # The official 1.0.0 binary returns 1 on --version. The mkarv script returns 0.
        for expected,cmd in ((1,[str(dest/"bin/ataqv"),"--version"]),(0,[sys.executable,str(dest/"bin/mkarv"),"--version"])):
            result=subprocess.run(cmd,capture_output=True,text=True,timeout=30)
            if result.returncode!=expected or result.stdout.strip()!="1.0.0" or (expected==1 and result.stderr.strip()):
                raise ValueError(f"Original 1.0.0 version check failed: {result.stderr[-240:]}")
        if not (dest/"share/ataqv/web/index.html").is_file():raise ValueError("Missing original mkarv templates")
        os.rename(dest,prefix)
    print("Installed original ataqv and mkarv 1.0.0. Use --bin-dir",prefix/"bin")


if __name__=="__main__":
    try:main()
    except (OSError,ValueError,subprocess.SubprocessError,tarfile.TarError) as exc:
        print(f"SKIP3. Original ataqv setup failed. {exc} Supply the verified release with --archive or point the CLI to a working installation with --bin-dir.",file=sys.stderr)
        sys.exit(3)
