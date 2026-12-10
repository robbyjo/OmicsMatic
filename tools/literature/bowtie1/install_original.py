#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify installed Bowtie tools or privately restore a pinned original 1.0.0 or 1.3.1 distribution."""
import argparse, importlib.util, json, os, platform, re, shutil, subprocess, sys, tempfile
from pathlib import Path, PurePosixPath
import hashlib, tarfile, urllib.request


HISTORICAL="85fad1d77775e773611c3d16f3d1fb527c32f4b7"
HISTORICAL_SHA="75116a703b51cb9b038eb15a6ebf2096bff9f8724c2a64207d0267c196a30d91"
HISTORICAL_BYTES=7813651


def historical(a,temp,dest):
    url="https://codeload.github.com/BenLangmead/bowtie/tar.gz/"+HISTORICAL
    if a.archive:
        archive=a.archive.resolve()
    elif a.allow_download:
        archive=temp/"source.tar.gz"
        req=urllib.request.Request(url,headers={"User-Agent":"OmicsMatic Bowtie installer"})
        with urllib.request.urlopen(req,timeout=120) as src,archive.open("xb") as out:
            for block in iter(lambda:src.read(1048576),b""):
                if out.tell()+len(block)>HISTORICAL_BYTES:raise ValueError("Original 1.0.0 source exceeds its exact archive size")
                out.write(block)
    else:
        raise ValueError("Supply the exact 1.0.0 source --archive or enable --allow-download")
    if archive.stat().st_size!=HISTORICAL_BYTES or hashlib.sha256(archive.read_bytes()).hexdigest()!=HISTORICAL_SHA:
        raise ValueError("Source archive differs from the pinned 1.0.0 release")
    if not all(shutil.which(exe) for exe in ("make","g++")):raise ValueError("Install GNU Make and a C++98-compatible C++ compiler")
    source=temp/"source";source.mkdir()
    with tarfile.open(archive) as tar:
        for member in tar:
            parts=PurePosixPath(member.name).parts
            if parts[:1]!=("bowtie-"+HISTORICAL,) or ".." in parts or not (member.isfile() or member.isdir()):
                raise ValueError("Unexpected path or file type in verified original source")
            target=source.joinpath(*parts[1:])
            if member.isdir():
                target.mkdir(parents=True,exist_ok=True)
            else:
                target.parent.mkdir(parents=True,exist_ok=True)
                with tar.extractfile(member) as inp,target.open("xb") as out:shutil.copyfileobj(inp,out)
                target.chmod(member.mode&0o777)
    programs=("bowtie","bowtie-build","bowtie-inspect")
    subprocess.run(["make","-j3","EXTRA_CXXFLAGS=-std=gnu++98",*programs],cwd=source,check=True)
    dest.mkdir()
    for name in (*programs,"LICENSE"):shutil.copy2(source/name,dest/name)


def check(directory,version):
    for name in ("bowtie","bowtie-build","bowtie-inspect"):
        exe=shutil.which(name,path=str(directory) if directory else None)
        if not exe:raise ValueError(f"Missing {name}")
        r=subprocess.run([exe,"--version"],capture_output=True,text=True,timeout=30)
        rows=(r.stdout+"\n"+r.stderr).strip().splitlines()
        if r.returncode or not any(re.search(r"\bversion\s+"+re.escape(version)+r"(?:\s|$)",row) for row in rows):
            raise ValueError(f"Expected {name} {version}: {rows[0] if rows else 'no version'}")
        print(name,Path(exe).resolve(),rows[0])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    action=p.add_mutually_exclusive_group(required=True)
    action.add_argument("--check",action="store_true")
    action.add_argument("--prefix",type=Path,help="New private installation directory")
    p.add_argument("--version",choices=("1.0.0","1.3.1"),default="1.3.1")
    p.add_argument("--bin-dir",type=Path)
    src=p.add_mutually_exclusive_group()
    src.add_argument("--archive",type=Path,help="Original 1.0.0 source tar.gz or official Linux 1.3.1 ZIP")
    src.add_argument("--allow-download",action="store_true")
    p.add_argument("--project-root",type=Path,default=Path(__file__).resolve().parents[3])
    a=p.parse_args()
    if a.check:
        check(a.bin_dir,a.version);return
    if platform.system()!="Linux" or (a.version=="1.3.1" and platform.machine().lower() not in ("amd64","x86_64")):
        raise ValueError("Use Linux for source restoration; the prebuilt 1.3.1 ZIP requires x86-64. Check existing compatible tools with --check")
    prefix=a.prefix.resolve()
    if prefix.exists():raise ValueError("Choose a new --prefix")
    prefix.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".bowtie1-install-",dir=prefix.parent) as td:
        temp=Path(td)
        dest=temp/"install"
        if a.version=="1.0.0":
            historical(a,temp,dest)
        else:
            resource=a.project_root/"src/main/resources/org/jlinalg/omics/bismark"
            spec=importlib.util.spec_from_file_location("omicsmatic_bismark_runtime",resource/"prepare_runtime.py")
            helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
            profile=json.loads((resource/"PROFILES.json").read_text())["packages"]["bowtie-1.3.1"]
            if a.archive:
                archive=a.archive.resolve()
                if helper.pin(archive)!=profile["archive"]:raise ValueError("ZIP differs from exact original 1.3.1 project pin")
            else:archive=helper.obtain(profile,"bowtie-1.3.1",temp,None,a.allow_download)
            helper.install_archive(archive,dest,profile)
        check(dest,a.version)
        os.rename(dest,prefix)
    print("Use --bin-dir",prefix)


if __name__=="__main__":
    try:main()
    except (OSError,RuntimeError,ValueError,tarfile.TarError,subprocess.SubprocessError) as exc:
        print(f"SKIP3. Bowtie setup could not complete. {exc}. Supply an existing version-matched runtime or the pinned source or binary archive; see docs/literature/bowtie1/ORIGINAL.md.",file=sys.stderr)
        sys.exit(3)
