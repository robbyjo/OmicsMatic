"""Verify source bytes installed by plotsr 1.0.0, dependencies, Agg and supported system fonts."""
import argparse
import hashlib
import importlib.metadata as md
import json
from pathlib import Path
import subprocess
import sys

COMMIT = "ce7641710f2f76ee6c09e1502a796a17b583f06f"


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for k in ("source","out","lock"):cli.add_argument("--"+k,required=True,type=Path)
    args=cli.parse_args()
    import matplotlib
    import plotsr
    import plotsr.scripts.func as func
    prefix=Path(sys.prefix)
    files={}
    for original in sorted((args.source/"plotsr").rglob("*.py")):
        rel=original.relative_to(args.source/"plotsr")
        installed=Path(plotsr.__file__).parent/rel
        if original.read_bytes()!=installed.read_bytes():raise ValueError("Installed scientific source differs: "+str(rel))
        files[rel.as_posix()]=hashlib.sha256(original.read_bytes()).hexdigest()
    version=subprocess.check_output([str(prefix/"bin/plotsr"),"--version"],text=True).strip()
    if version!=md.version("plotsr") or version!="1.0.0":raise ValueError("Source version mismatch")
    subprocess.run([sys.executable,"-m","pip","check"],check=True)
    records=[json.loads(p.read_text()) for p in sorted((prefix/"conda-meta").glob("*.json"))]
    explicit="@EXPLICIT\n"+"".join(r["url"]+"#"+r["md5"]+"\n" for r in records)
    with args.lock.open("x") as out:out.write(explicit)
    matplotlib.use("Agg")
    figfont="DejaVu Sans"
    if figfont not in func.FONT_NAMES:raise ValueError("Missing qualified open font")
    result=dict(status="PASS",repository="https://github.com/schneebergerlab/plotsr",commit=COMMIT,license="MIT",
                upstream_version=version,authentic_sources_sha256=files,conda_packages=len(records),
                conda_lock_sha256=hashlib.sha256(args.lock.read_bytes()).hexdigest(),deployed_interpreter=sys.executable,
                dependencies={k:md.version(k) for k in ["matplotlib","numpy","pandas","Pillow"]},
                source_font_availability={"Arial":"Arial" in func.FONT_NAMES,figfont:True},backend=matplotlib.get_backend(),
                python=sys.version.split()[0],pip_check_passed=True)
    with args.out.open("x") as out:json.dump(result,out,indent=2);out.write("\n")


if __name__=="__main__":
    main()
