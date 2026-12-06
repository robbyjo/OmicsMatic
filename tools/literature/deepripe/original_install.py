"""Install the qualified CPU-only DeepRiPe interpretation runtime using the pinned public distributions."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import urllib.request


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",type=Path,required=True)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--micromamba",type=Path,required=True)
    p.add_argument("--refs",type=Path,help="Local originals restored according to ORIGINAL-REFERENCES.json")
    a=p.parse_args();root=a.prefix.absolute();root.mkdir(parents=True,exist_ok=False)
    cache=a.cache.absolute();cache.mkdir(parents=True,exist_ok=True)
    source=Path(__file__).parent
    env=os.environ.copy();env.update(MAMBA_ROOT_PREFIX=str(cache/"mamba"),PIP_CACHE_DIR=str(cache/"pip"))
    subprocess.run([str(a.micromamba),"create","-y","--no-rc","-p",str(root/"python"),
                    "--file",str(source/"original_conda.txt")],env=env,check=True)
    conda=json.loads((source/"original_conda_sha256.json").read_text())
    for filename,expected in conda.items():
        if sha(cache/"mamba/pkgs"/filename)!=expected:raise ValueError("Conda archive checksum failed: "+filename)
    py=root/"python/bin/python3"
    subprocess.run([str(py),"-m","pip","install","--require-hashes","--no-deps","-r",str(source/"original_pip.txt")],
                   env=env,check=True)
    pin=json.loads((source/"original_sources.json").read_text()); (root/"models").mkdir()
    for path,info in pin["files"].items():
        if not path.endswith(".h5") and path!="LICENSE":continue
        if a.refs: archive=a.refs/path
        else:
            archive=cache/"upstream"/path
            archive.parent.mkdir(parents=True,exist_ok=True)
            with urllib.request.urlopen(pin["source_root"]+path,timeout=120) as resp,archive.open("wb") as dest:
                shutil.copyfileobj(resp,dest)
        if sha(archive)!=info["sha256"] or archive.stat().st_size!=info["bytes"]:raise ValueError("Wrong source model or notice: "+path)
        target=(root/"models"/archive.name) if path.endswith(".h5") else root/"LICENSE"
        shutil.copyfile(archive,target)
    subprocess.run([str(py),"-I","-c",
                    "import h5py,keras,tensorflow as tf;assert (h5py.__version__,keras.__version__,tf.__version__)==('2.9.0','2.2.4','1.1.0')"],
                   env=env,check=True)


if __name__=="__main__":
    main()
