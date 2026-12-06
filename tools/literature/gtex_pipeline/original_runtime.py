"""Record or restore the Linux Python 3.12 runtime used for the unmodified Broad scripts."""
import argparse
import email
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import zipfile

BROAD = "728ea22d24361cf659e10dd0ff71e2faecbeab03"
PYQTL = "4f731a0514df6704ba44834e33b80a38edbb2d48"
SCRIPTS = {"rnaseq/src/aggregate_rsem_results.py":"a457d4dd2b5d3e459902a0b27e7b4a0534ba6e540c778f373995cdf17e824e67","qtl/src/eqtl_prepare_expression.py":"38ae4fadb2c1b10d8ea9ee0f878c77ff99e5efe0cc3d626ee6e5c082a22c3f65","LICENSE.txt":"6536c78f555e936dc69a144f583fa95e0e7460d5ee94cdc480853ab6f06971e3"}
MODULES = {"io.py":"e906f9d1b0f40a140d514a15b41d44c249775044929a271afecc062ab19d7473","norm.py":"10079e9d700a08bcbce39b4fc0a0b399b9a72a2de70f243df234171dc2c5c8bf"}
VERSIONS = {"qtl":"0.1.10","pandas":"2.2.3","numpy":"1.26.4","scipy":"1.13.1","pyarrow":"17.0.0","tables":"3.10.1"}

def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_subparsers(dest="mode",required=True)
    v=group.add_parser("verify");v.add_argument("--source",type=Path,required=True);v.add_argument("--wheels",type=Path,required=True);v.add_argument("--lock-out",type=Path,required=True);v.add_argument("--out",type=Path,required=True)
    r=group.add_parser("install");r.add_argument("--prefix",type=Path,required=True);r.add_argument("--lock",type=Path,required=True)
    a=p.parse_args()
    if sys.version_info[:2]!=(3,12) or platform.system()!="Linux" or platform.machine()!="x86_64":
        p.exit(3,"SKIP: select Linux x86-64 and Python 3.12 for this wheel lock.\n")
    if a.mode=="install":
        if a.prefix.exists():p.exit(2,"Choose a new installation prefix.\n")
        subprocess.run([sys.executable,"-m","venv","--without-pip",str(a.prefix)],check=True)
        subprocess.run([sys.executable,"-m","pip","--python",str(a.prefix/"bin/python"),"install","--require-hashes","--only-binary=:all:","-r",str(a.lock)],check=True)
        return
    import qtl.io, qtl.norm
    wd=Path(qtl.io.__file__).parent
    for d,filehash in SCRIPTS.items():
        if sha(a.source/d)!=filehash:raise ValueError("Unexpected Broad source: "+d)
    for d,filehash in MODULES.items():
        if sha(wd/d)!=filehash:raise ValueError("Wheel differs from original pyqtl tag: "+d)
    for k,v in VERSIONS.items():
        if importlib.metadata.version(k)!=v:raise ValueError("Unexpected library version: "+k)
    closure={}
    for wh in sorted(a.wheels.glob("*.whl")):
        with zipfile.ZipFile(wh) as z:
            meta=email.message_from_bytes(z.read(next(n for n in z.namelist() if n.endswith(".dist-info/METADATA"))))
        key, version = meta["Name"], meta["Version"]
        if key in closure or importlib.metadata.version(key)!=version:raise ValueError("Duplicate/mismatched wheel")
        closure[key]=(version,sha(wh))
    canonical=lambda name:name.lower().replace("_","-")
    if {canonical(d.metadata["Name"]) for d in importlib.metadata.distributions()}!={canonical(k) for k in closure}:raise ValueError("Wheel lock omits an installed package")
    with a.lock_out.open("x") as f:
        for k,(v,h) in sorted(closure.items(),key=lambda z:z[0].lower()):f.write(f"{k}=={v} --hash=sha256:{h}\n")
    tools={}
    for name in ("bgzip","tabix"):
        exe=shutil.which(name)
        if not exe:p.exit(3,"SKIP: install HTSlib bgzip and tabix on PATH.\n")
        tools[name]={"version":subprocess.check_output([exe,"--version"],text=True).splitlines()[0],"sha256":sha(exe)}
    with a.out.open("x") as f:
        json.dump(dict(status="PASS",broad_commit=BROAD,broad_files=SCRIPTS,broad_license="BSD-3-Clause",pyqtl_commit=PYQTL,pyqtl_wheel_matches_tag=MODULES,python=platform.python_version(),core_packages=VERSIONS,linux_wheel_count=len(closure),linux_wheel_lock_sha256=sha(a.lock_out),htslib=tools,selection="The original Broad Dockerfile installed qtl without a version pin. PyPI qtl 0.1.10 was the latest public release at the pinned pipeline revision. The recorded environment was chosen for this validation."),f,indent=2)
        f.write("\n")

if __name__=="__main__":main()
