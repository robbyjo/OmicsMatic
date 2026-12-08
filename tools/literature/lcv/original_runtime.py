"""Verify and optionally install two upstream R source files privately, without rehosting code."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import urllib.request

PIN="39950a8b9c67d812a5f7ec8a1df6951942cb258e"
HASHES={"RunLCV.R":"3a3adbe1436d17f07ed3e16ad6a19be11f0efad6f1bef64f9ddabecaba7e4a0b",
        "MomentFunctions.R":"ecc71e512ff36a0be51fa14467e30286f98212017661fcf8ccf8bb937410d0e8"}
PREFIX=Path.home()/".local/opt/omicsmatic/lcv"/PIN/"R"
def sha(p):
    with p.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()
def save(p,v):
    p.write_text(json.dumps(v,indent=2)+"\n")
def main(out,install):
    os.umask(0o077)
    if install:PREFIX.mkdir(parents=True,exist_ok=True)
    for name,h in HASHES.items():
        file=PREFIX/name
        if install and not file.exists():
            link=f"https://raw.githubusercontent.com/lukejoconnor/LCV/{PIN}/R/{name}"
            with urllib.request.urlopen(link,timeout=30) as incoming:data=incoming.read()
            assert hashlib.sha256(data).hexdigest()==h
            with file.open("xb") as f:f.write(data)
        assert sha(file)==h
    r=subprocess.check_output(["Rscript","--version"],text=True).strip()
    smoke=subprocess.run(["Rscript","--vanilla","-e",'source("RunLCV.R"); source("MomentFunctions.R"); stopifnot(is.function(RunLCV),is.function(EstimateK4))'],cwd=PREFIX,check=True)
    save(out,dict(status="PASS",commit=PIN,source="https://github.com/lukejoconnor/LCV/tree/"+PIN,
        source_sha256=HASHES,r=r,dependencies=["base","stats"],install_location="$HOME/.local/opt/omicsmatic/lcv/"+PIN+"/R",
        license_observation="No repository-wide software license was found at this commit. The authors provide instructions to run the two public R files on GWAS data. The unmodified runtime is installed privately; neither file is redistributed.",
        original_api="RunLCV",standalone_import=smoke.returncode==0))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("out",type=Path);p.add_argument("--install",action="store_true");args=p.parse_args();main(args.out,args.install)
