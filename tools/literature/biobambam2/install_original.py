#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check an installed release or privately restore the official biobambam2 Linux archive."""
import argparse, hashlib, os, platform, shutil, subprocess, sys, tarfile, tempfile, urllib.request
from pathlib import Path, PurePosixPath

PINS = {
    "2.0.79": ("20171006114010", 23003255, "8e0589913f79ffec92b2fca7c231a7ec02cf9323a23bc357c46110bd5a404e10"),
    "2.0.76": ("20170808165339", 21567521, "29da3468be5ed5c25c77f38fc42a19b6bc015adc1c932be32463de8467d780ac"),
}
ALL_TOOLS=("bamadapterfind","bamadapterclip","bamreset","bam12auxmerge","bammarkduplicates","bamsormadup","bamstreamingmarkduplicates")

def check(bins,version):
    for name in ALL_TOOLS if version=="2.0.79" else ("bammarkduplicates",):
        exe=shutil.which(name,path=str(bins.resolve()) if bins is not None else None)
        if not exe: raise ValueError(f"Missing {name}")
        p=subprocess.run([exe,"--version"],capture_output=True,text=True,timeout=20)
        if p.returncode or f"This is biobambam2 version {version}." not in (p.stdout+p.stderr).splitlines():
            raise ValueError(f"Expected {name} from release {version}")
        print(name,version)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    op=p.add_mutually_exclusive_group(required=True)
    op.add_argument("--check",action="store_true")
    op.add_argument("--prefix",type=Path,help="New private directory containing bin, lib and original distribution data")
    p.add_argument("--bin-dir",type=Path)
    p.add_argument("--version",choices=PINS,default="2.0.79")
    src=p.add_mutually_exclusive_group()
    src.add_argument("--archive",type=Path)
    src.add_argument("--allow-download",action="store_true")
    a=p.parse_args()
    if a.check:
        check(a.bin_dir,a.version);return
    if platform.system()!="Linux" or platform.machine().lower() not in {"x86_64","amd64"}:
        raise ValueError("The official binary restore requires Linux x86-64. Use --check for an existing compatible build")
    if not hasattr(tarfile,"data_filter"): raise ValueError("Use Python 3.12 or a patched Python with tarfile.data_filter")
    if not a.archive and not a.allow_download: raise ValueError("Supply the pinned --archive or explicitly enable --allow-download")
    prefix=a.prefix.resolve()
    if prefix.exists():raise ValueError("Choose a new --prefix directory")
    prefix.parent.mkdir(parents=True,exist_ok=True)
    stamp,size,digest=PINS[a.version]
    tag=a.version+"-release-"+stamp
    host="x86_64-etch-linux-gnu"
    name=f"biobambam2-{tag}-{host}.tar.gz"
    with tempfile.TemporaryDirectory(prefix=".biobambam2-",dir=prefix.parent) as td:
        temp=Path(td)
        if a.archive:
            archive=a.archive.resolve()
        else:
            archive=temp/name
            url=f"https://github.com/gt1/biobambam2/releases/download/{tag}/{name}"
            with urllib.request.urlopen(url,timeout=100) as remote,archive.open("xb") as local:
                for block in iter(lambda:remote.read(1048576),b""):
                    if local.tell()+len(block)>size:raise ValueError("Download exceeds published release size")
                    local.write(block)
        if archive.stat().st_size!=size or hashlib.sha256(archive.read_bytes()).hexdigest()!=digest:
            raise ValueError("Archive does not match the exact selected release")
        root=PurePosixPath("biobambam2",tag,host)
        payload=temp/"payload";payload.mkdir()
        with tarfile.open(archive) as tar:
            for item in tar:
                path=PurePosixPath(item.name)
                if not path.is_relative_to(root) or ".." in path.parts:
                    raise ValueError("Unexpected archive member")
                tar.extract(item,payload,filter="data")
        installed=payload.joinpath(*root.parts)
        check(installed/"bin",a.version)
        os.rename(installed,prefix)
    print("Use --bin-dir",prefix/"bin","--version",a.version)

if __name__=="__main__":
    try:main()
    except (OSError,ValueError,tarfile.TarError,subprocess.SubprocessError) as exc:
        print(f"SKIP3. {exc}. Supply a complete compatible release, or see docs/literature/biobambam2/ORIGINAL.md.",file=sys.stderr)
        sys.exit(3)
