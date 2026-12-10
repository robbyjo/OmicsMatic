"""Restore the private Cutadapt version selected for Trim Galore 0.5.0 and verify its legacy FASTQ option."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import tarfile
import zipfile
import requests


PACKAGES = (
    ("python.tar.bz2", "https://conda.anaconda.org/conda-forge/linux-64/python-3.7.12-hb7a2778_100_cpython.tar.bz2", "md5", "2d94b3e6a9fdaf83f6955d008c8011a7"),
    ("cutadapt.tar.bz2", "https://conda.anaconda.org/bioconda/linux-64/cutadapt-1.18-py37h14c3975_1.tar.bz2", "md5", "6e526ee790f6e8da00f72c12d472bddf"),
    ("xopen.whl", "https://files.pythonhosted.org/packages/ee/c5/769c3463cb099d9bcec432a5b08b443e0e2b6bf62e66c4ec62fd4b7f3fd1/xopen-0.7.3-py2.py3-none-any.whl", "sha256", "52c4b1344a50a909a6ad87024dd9c4ac2b02172019498ca92174dc159dbdecb1")
)


def unpack(root, file):
    if file.suffix == ".whl":
        site=root/"lib/python3.7/site-packages"
        with zipfile.ZipFile(file) as z:
            for item in z.namelist():
                if item.endswith(".py"):
                    dest=site/item
                    if not dest.resolve().is_relative_to(site):
                        raise ValueError("Invalid wheel path")
                    dest.parent.mkdir(parents=True,exist_ok=True)
                    dest.write_bytes(z.read(item))
        return
    with tarfile.open(file,"r:bz2") as tf:
        for item in tf:
            if not item.isfile() or not (item.name.startswith("lib/python3.7/") or item.name in
                    {"bin/python3.7m","bin/python3.7","lib/libpython3.7m.so.1.0","bin/cutadapt"}):
                continue
            dest=root/item.name
            if not dest.resolve().is_relative_to(root):
                raise ValueError("Invalid package path")
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(tf.extractfile(item).read())
            if item.name.startswith("bin/"):
                dest.chmod(0o755)


def install(root):
    root.mkdir(exist_ok=True)
    lock=[]
    for name,url,algorithm,expected in PACKAGES:
        file=root/name
        if not file.exists():
            temp=root/(name+".part")
            with requests.get(url,stream=True,timeout=(15,100)) as reply, temp.open("wb") as sink:
                reply.raise_for_status()
                for block in reply.iter_content(1024*1024):
                    sink.write(block)
            temp.replace(file)
        with file.open("rb") as stream:
            if hashlib.file_digest(stream,algorithm).hexdigest()!=expected:
                raise ValueError("Invalid original package: "+name)
        with file.open("rb") as stream:
            lock.append({"url":url,"file":name,"bytes":file.stat().st_size,"sha256":hashlib.file_digest(stream,"sha256").hexdigest()})
        unpack(root,file)
    exe=root/"cutadapt"
    binary=next(p for p in (root/"bin/python3.7m",root/"bin/python3.7") if p.is_file())
    exe.write_text("#!/bin/sh\nexport PYTHONHOME="+shlex.quote(str(root))+"\nexport PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1\nexport LD_LIBRARY_PATH="+shlex.quote(str(root/"lib"))+'\nexec '+shlex.quote(str(binary))+" -B "+shlex.quote(str(root/"bin/cutadapt"))+' "$@"\n')
    exe.chmod(0o755)
    if subprocess.check_output([exe,"--version"],text=True).strip()!="1.18":
        raise ValueError("Cutadapt version mismatch")
    probe=subprocess.run([exe,"-f","fastq","-a","TTTT","-"],input=b"@control\nACGTTTTT\n+\nIIIIIIII\n",capture_output=True,check=True)
    if not probe.stdout.startswith(b"@control\nACG\n"):
        raise ValueError("Trim Galore argument probe failed: "+repr(probe.stdout))
    (root/"runtime.json").write_text(json.dumps({"status":"PASS","version":"1.18","locked":lock},indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    install(parser.parse_args().folder.resolve())
