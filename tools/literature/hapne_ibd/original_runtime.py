"""Verify the installed wheel against source and record enough Python version detail for reproduction."""
import argparse,hashlib,importlib.metadata,json,platform,subprocess,sys,tarfile,zipfile
from pathlib import Path
def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);r=a.parse_args().root.resolve();p=r/"refs"
    package=importlib.metadata.distribution("hapne");assert package.version=="1.20240807"
    wheel=p/"hapne-1.20240807-py3-none-any.whl";commit="1c0d794ff6b733823a5cfce49ebdac039a0534a1";archive=p/("HapNe-"+commit+".tar.gz")
    with zipfile.ZipFile(wheel) as z,tarfile.open(archive) as t:
        members={e.name.split("/src/",1)[1]:e for e in t if e.isfile() and "/src/hapne/" in e.name}
        tested={}
        for f in z.namelist():
            if not f.startswith("hapne/") or not f.endswith((".py",".txt")):continue
            data=z.read(f);assert data==t.extractfile(members[f]).read() and data==package.locate_file(f).read_bytes(),f
            tested[f]=hashlib.sha256(data).hexdigest()
    names=["hapne","numpy","pandas","pandas-plink","scipy","scikit-learn","llvmlite","numba","matplotlib","tqdm","setuptools"]
    env={d.metadata["Name"]:d.version for d in importlib.metadata.distributions() if d.metadata["Name"]}
    report=dict(status="PASS",release=package.version,commit=commit,license="GPL-3.0-or-later",python=platform.python_version(),system=platform.system(),architecture=platform.machine(),provenance="Release commit and PyPI wheel predate P180. The study provides no exact version or inference configuration.",wheel_sha256=digest(wheel),source_archive_sha256=digest(archive),source_and_wheel_and_install_files=tested,core_packages={k:importlib.metadata.version(k) for k in names},locked_packages=sorted(k+"=="+v for k,v in env.items() if k.lower()!="pip"),private_runtime="$HOME/.local/opt/omicsmatic/hapne/1.20240807/bin/python")
    (r/"ORIGINAL-RUNTIME.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
