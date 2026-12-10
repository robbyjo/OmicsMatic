#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check installed Bowtie tools or restore the project's pinned official 1.3.1 archive."""
import argparse, importlib.util, json, os, platform, re, shutil, subprocess, sys, tempfile
from pathlib import Path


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
    src.add_argument("--archive",type=Path,help="Complete original Linux 1.3.1 ZIP")
    src.add_argument("--allow-download",action="store_true")
    p.add_argument("--project-root",type=Path,default=Path(__file__).resolve().parents[3])
    a=p.parse_args()
    if a.check:
        check(a.bin_dir,a.version);return
    if a.version!="1.3.1":
        raise ValueError("Prebuilt restore supports 1.3.1. Build historical 1.0.0 as documented and use --check --version 1.0.0 --bin-dir DIR")
    if platform.system()!="Linux" or platform.machine().lower() not in ("amd64","x86_64"):
        raise ValueError("The original prebuilt restore requires x86-64 Linux. Check a compatible installation with --check")
    prefix=a.prefix.resolve()
    if prefix.exists():raise ValueError("Choose a new --prefix")
    resource=a.project_root/"src/main/resources/org/jlinalg/omics/bismark"
    spec=importlib.util.spec_from_file_location("omicsmatic_bismark_runtime",resource/"prepare_runtime.py")
    helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
    profile=json.loads((resource/"PROFILES.json").read_text())["packages"]["bowtie-1.3.1"]
    prefix.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".bowtie1-install-",dir=prefix.parent) as td:
        temp=Path(td)
        if a.archive:
            archive=a.archive.resolve()
            if helper.pin(archive)!=profile["archive"]:raise ValueError("ZIP differs from exact original 1.3.1 project pin")
        else:
            archive=helper.obtain(profile,"bowtie-1.3.1",temp,None,a.allow_download)
        dest=temp/"install"
        helper.install_archive(archive,dest,profile)
        check(dest,"1.3.1")
        os.rename(dest,prefix)
    print("Use --bin-dir",prefix)


if __name__=="__main__":
    try:main()
    except (OSError,RuntimeError,ValueError,subprocess.SubprocessError) as exc:
        print(f"SKIP3. Bowtie setup could not complete. {exc}. Supply an existing version-matched runtime or the pinned release ZIP; see docs/literature/bowtie1/ORIGINAL.md.",file=sys.stderr)
        sys.exit(3)
