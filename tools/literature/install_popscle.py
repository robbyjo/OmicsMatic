"""Install the paper-reported popscle v0.1-beta locally without system changes."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen

REV="7b141e3033d5739e474cf3a7eab000504852ed8f"
POPSCLE=("https://codeload.github.com/statgen/popscle/tar.gz/"+REV,"60755f3cf09b273e5e1757f176007686ea0a34a34d53c2b2df91d8c052e89c10")
HTS=("https://github.com/samtools/htslib/releases/download/1.9/htslib-1.9.tar.bz2","e04b877057e8b3b8425d957f057b42f0e8509173621d3eccaedd0da607d9929a")

def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def fetch(root,name,source):
    archive=root/(name+".tar")
    with urlopen(source[0],timeout=120) as src,archive.open("xb") as dst:shutil.copyfileobj(src,dst)
    if digest(archive)!=source[1]:raise ValueError(name+" source checksum differs")
    directory=root/name
    with tarfile.open(archive) as t:t.extractall(directory,filter="data")
    folder,=directory.iterdir()
    return folder

def record(exe):
    return f"source_revision={REV}\nhtslib=1.9\nbinary_sha256={digest(exe)}\n"

def install(home,jobs):
    if home.exists():
        if (home/"runtime.properties").read_text()!=record(home/"popscle"):raise ValueError("Existing runtime differs; select a new private prefix")
        return
    home.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix=".popscle-",dir=home.parent) as tmp:
        root=Path(tmp);src=fetch(root,"source",POPSCLE);hts=fetch(root,"hts",HTS)
        subprocess.run(["./configure","--disable-libcurl"],cwd=hts,check=True)
        subprocess.run(["make",f"-j{jobs}","libhts.a"],cwd=hts,check=True)
        build=root/"build"
        args=["cmake","-S",src,"-B",build,"-DCMAKE_BUILD_TYPE=Release","-DCMAKE_CXX_FLAGS=-include limits",
              "-DHTS_INCLUDE_DIRS="+str(hts),"-DHTS_LIBRARIES="+str(hts/"libhts.a")]
        if "#define HAVE_LIBDEFLATE 1" in (hts/"config.h").read_text():
            args.append("-DCMAKE_CXX_STANDARD_LIBRARIES=-ldeflate")
        curl=subprocess.check_output(["cc","-print-file-name=libcurl.so"],text=True).strip()
        if Path(curl).is_file():args.append("-DCURLLIB="+curl)
        subprocess.run(args,check=True);subprocess.run(["cmake","--build",build,"-j",str(jobs)],check=True)
        prefix=root/"runtime";prefix.mkdir()
        exe=prefix/"popscle";shutil.copy2(src/"bin/popscle",exe)
        help_text=subprocess.run([exe],capture_output=True,text=True)
        if "dsc-pileup" not in help_text.stdout+help_text.stderr:raise ValueError("Built program lacks dsc-pileup")
        shutil.copy2(src/"LICENSE",prefix/"LICENSE-popscle")
        shutil.copy2(hts/"LICENSE",prefix/"LICENSE-htslib")
        (prefix/"runtime.properties").write_text(record(exe))
        os.rename(prefix,home)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--home",required=True,type=Path)
    p.add_argument("--jobs",type=int,default=2);a=p.parse_args()
    try:
        if not 1<=a.jobs<=256:raise ValueError("Choose 1–256 build jobs")
        install(a.home.absolute(),a.jobs)
        print("Installed and verified",a.home)
    except Exception as e:
        p.exit(3,f"SKIPPED INSTALLATION. {e}. See docs/popscle.md for prerequisites.\n")
