"""Install the two study-era PRS-CSx revisions in a new private environment."""
import argparse
import hashlib
import json
from pathlib import Path
import os
import subprocess
import sys
import urllib.request
import venv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--home",type=Path,required=True,help="new runtime directory")
    parser.add_argument("--lock",type=Path,default=Path(__file__).resolve().parents[2]/"src/main/resources/org/jlinalg/omics/prscsx-runtime.json")
    args = parser.parse_args()
    lock = json.loads(args.lock.read_bytes())
    if f"{sys.version_info.major}.{sys.version_info.minor}" != lock["python"]:
        parser.error("Run this installer with Python "+lock["python"])
    home = args.home.expanduser().resolve()
    home.mkdir(parents=True,exist_ok=False)
    venv.EnvBuilder(with_pip=False).create(home/"env")
    python = home/"env"/("Scripts/python.exe" if os.name=="nt" else "bin/python")
    subprocess.run([sys.executable,"-m","pip","--python",str(python),"install","--only-binary=:all:",
                    "--disable-pip-version-check","--no-cache-dir",*(f"{p}=={v}" for p,v in lock["packages"].items())],check=True)
    for name,profile in lock["profiles"].items():
        dst = home/name
        dst.mkdir()
        for filename,expected in profile["files"].items():
            url = "https://raw.githubusercontent.com/getian107/PRScsx/"+profile["revision"]+"/"+filename
            with urllib.request.urlopen(url,timeout=60) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest()!=expected:
                raise ValueError("Unexpected source SHA-256 for "+name+"/"+filename)
            (dst/filename).write_bytes(data)
        subprocess.run([str(python),"-B",str(dst/"PRScsx.py"),"--help"],check=True,stdout=subprocess.DEVNULL)
    print("PRS-CSx runtime ready at",home)


if __name__=="__main__":
    try:
        main()
    except (OSError,subprocess.CalledProcessError,ValueError) as exc:
        sys.exit("INSTALLATION INCOMPLETE: "+str(exc)+"\nCheck Python, pip, network access and the destination. Retry with a new directory.")
