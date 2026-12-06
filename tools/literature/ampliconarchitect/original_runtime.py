"""Fingerprint the installed AA/Clarabel release, its original source, and every selected wheel."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
import urllib.request

REV="c3350be450bd24bbd34891428be1dce1c78a059b"
HIST="446950f0cdf3c70eae42794027a5d6452594c0b3"
SRC_SHA="af2205378296ec80ba62f24153300ee16a2acaa050b4939bed88ca63c6b32279"
OLD_SHA="f39241d2e5388de01eb40b89e4a44d524468bdf84d32d8483b11aefbdf7797e8"


def hash_file(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def source_rows(archive,rev,expected,installed=None):
    if hash_file(archive)!=expected:
        raise ValueError("Unexpected source archive")
    root="AmpliconArchitect-"+rev+"/"
    with tarfile.open(archive) as tar:
        files={}
        for m in tar:
            if m.isfile() and (m.name==root+"LICENSE" or m.name.startswith(root+"src/") and m.name.endswith(".py")):
                name=m.name[len(root):]
                files[name]=hashlib.sha256(tar.extractfile(m).read()).hexdigest()
                if installed and hash_file(installed/name)!=files[name]:
                    raise ValueError("Installed source mismatch: "+name)
    return {"revision":rev,"source":"https://codeload.github.com/AmpliconSuite/AmpliconArchitect/tar.gz/"+rev,
            "bytes":archive.stat().st_size,"sha256":expected,"source_sha256":files}


def main():
    ap=argparse.ArgumentParser(__doc__)
    for k in ("source-archive","historical-archive","installed","python","legacy-python","work","out"):
        ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    a.work.mkdir(parents=True,exist_ok=False)
    if a.out.exists():
        raise FileExistsError(a.out)
    p=a.python
    script=a.installed/"src/AmpliconArchitect.py"
    assert subprocess.check_output([p,script,"--version"],text=True).strip()=="AmpliconArchitect version 1.6.r2"
    command=[p,"-m","pip","--disable-pip-version-check"]
    lock=subprocess.check_output(command+["freeze","--all"],text=True)
    requirements=a.work/"requirements.txt"
    requirements.write_text(lock)
    result=subprocess.run(command+["download","--no-cache-dir","--only-binary=:all:","--no-deps","-r",requirements,
                                   "-d",a.work],check=True,capture_output=True,text=True)
    wheels=[]
    for f in sorted(a.work.glob("*.whl")):
        name,version,*_=f.name.split("-")
        meta=json.load(urllib.request.urlopen(f"https://pypi.org/pypi/{name}/{version}/json"))
        record,=[j for j in meta["urls"] if j["filename"]==f.name]
        h=hash_file(f)
        if record["digests"]["sha256"]!=h or record["size"]!=f.stat().st_size:
            raise ValueError("PyPI digest mismatch: "+f.name)
        wheels.append({"name":name,"version":version,"filename":f.name,"bytes":f.stat().st_size,
                       "sha256":h,"source":record["url"]})
    assert len(wheels)==len(lock.splitlines())
    report={"status":"PASS","release":"1.6.r2","release_sha256":SRC_SHA,"revision":REV,
            "modern_source":source_rows(a.source_archive,REV,SRC_SHA,a.installed),
            "historical_source":source_rows(a.historical_archive,HIST,OLD_SHA),
            "python":subprocess.check_output([p,"--version"],text=True).strip(),"packages":wheels,
            "solver":"Clarabel","clarabel_license":"Apache-2.0","original_license":"University of California research, education and nonprofit notice; commercial use requires permission.",
            "license_source":"https://github.com/AmpliconSuite/AmpliconArchitect/blob/"+REV+"/LICENSE",
            "clarabel_license_source":"https://github.com/oxfordcontrol/Clarabel.rs/blob/v0.11.1/LICENSE.md",
            "historical_readme":"https://github.com/AmpliconSuite/AmpliconArchitect/blob/"+HIST+"/README.md",
            "historical_paper_release":"1.2, patch/commit not specified in P042",
            "historical_reference":"The literal 1.2 source is the parent of the first 1.3 merge. A separate commit d33fb256332c3abab34bd877171cb11570ec8452 identifies itself as 1.2_r2.",
            "legacy_python":subprocess.check_output([a.legacy_python,"-c","import sys;print(sys.version.split()[0])"],text=True).strip(),
            "legacy_mosek_module_present":subprocess.check_output([a.legacy_python,"-c","import pkgutil;print(pkgutil.find_loader('mosek') is not None)"],text=True).strip()=="True",
            "legacy_license_environment_configured":any(bool(os.environ.get(k)) for k in ("MOSEKLM_LICENSE_FILE","LM_LICENSE_FILE")),
            "legacy_standard_readable_license_present":any(x.is_file() and os.access(x,os.R_OK) for x in
                     (Path.home()/"mosek/mosek.lic",Path.home()/".mosek/mosek.lic",Path("/opt/mosek/mosek.lic"),Path("/etc/mosek.lic"))),
            "modern_python_mosek_installed":subprocess.check_output([p,"-c","import importlib.util;print(importlib.util.find_spec('mosek') is not None)"],text=True).strip()=="True"}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
