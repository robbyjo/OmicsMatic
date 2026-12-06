"""Complete or restore the genuine public ampliconseq 1.0 runtime on Linux amd64."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

RELEASE="48e81e68c12eac2e161b5fda80a6fbfed77eb709"
NF="294376ec555695ee0b92e21477600f97c113f2d1ed3fb1f480daf2ee439c4626"
PROOT="db185300a9daabbce86aca7632d8c7fdc4249f6f153171954013b70c5f491ec0"
SOURCE="4cfa29431047368fb97ea35c08c94bc5f944e1625b068758d22b78a84e779697"
OCI="e16be549da80bf369330521adff640cb01d7ed7a3190f5f0898aeaf8fd35585d"

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def obtain(base,name,url,expected):
    path=base/name
    if not path.exists():
        subprocess.run(["curl","-fsSL","--retry","3",url,"-o",path],check=True)
    if sha(path)!=expected:raise ValueError("Checksum mismatch "+name)
    return path

def install(src,dst):
    if dst.exists():
        if sha(src)!=sha(dst):raise ValueError("Existing installation differs: "+str(dst))
    else:shutil.copyfile(src,dst)
    dst.chmod(0o755)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("prefix","cache","umoci","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();prefix=a.prefix.resolve();cache=a.cache.resolve()
    if prefix==cache or prefix in cache.parents or cache in prefix.parents:raise ValueError("Separate deployment/cache roots required")
    cache.mkdir(parents=True,exist_ok=True);prefix.mkdir(parents=True,exist_ok=True);(prefix/"bin").mkdir(exist_ok=True);(prefix/"support").mkdir(exist_ok=True)
    if not (prefix/"OCI.json").is_file():
        subprocess.run([sys.executable,Path(__file__).with_name("original_image.py"),"--prefix",prefix,"--cache",cache/"oci-cache","--umoci",a.umoci],check=True)
    image=json.loads((prefix/"OCI.json").read_bytes())
    if image["manifest_sha256"]!=OCI:raise ValueError("Existing image differs from the tested release")
    items={"upstream_source":("ampliconseq-1.0.tar.gz","https://codeload.github.com/crukci-bioinformatics/ampliconseq/tar.gz/"+RELEASE,SOURCE),
           "nextflow":("nextflow-25.10.0-dist","https://github.com/nextflow-io/nextflow/releases/download/v25.10.0/nextflow-25.10.0-dist",NF),
           "proot":("proot-5.5.0","https://github.com/proot-me/proot/releases/download/v5.5.0/proot",PROOT)}
    assets={k:obtain(cache,*v) for k,v in items.items()}
    install(assets["nextflow"],prefix/"bin/nextflow");install(assets["proot"],prefix/"support/proot");install(Path(__file__).with_name("original_guest.py"),prefix/"bin/exec")
    wrapper=prefix/"bin/Rscript";script='#!/bin/sh\nexec "$(dirname "$0")/exec" Rscript "$@"\n'
    if wrapper.exists() and wrapper.read_text()!=script:raise ValueError("Existing Rscript launcher differs")
    wrapper.write_text(script);wrapper.chmod(0o755)
    source=prefix/"source";source.mkdir(exist_ok=True)
    with tarfile.open(assets["upstream_source"]) as archive:
        for entry in archive:
            if not entry.isfile():continue
            parts=Path(entry.name).parts
            if parts[0]!="ampliconseq-"+RELEASE or ".." in parts:raise ValueError("Unexpected path in source archive")
            dest=source.joinpath(*parts[1:]);data=archive.extractfile(entry).read()
            if dest.exists():
                if dest.read_bytes()!=data:raise ValueError("Existing source differs: "+str(dest))
            else:
                dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data);dest.chmod(entry.mode & 0o755)
    root=prefix/"image/rootfs/opt/miniforge3/envs/ampliconseq"
    packages=sorted([{"name":record["name"],"version":record["version"],"build":record["build"],"sha256":record.get("sha256")} for f in (root/"conda-meta").glob("*.json") if (record:=json.loads(f.read_bytes()))],key=lambda x:x["name"])
    expected={"r-base":"4.3.3","r-fitdistrplus":"1.2_4","vardict-java":"1.8.3","gatk4":"4.6.2.0","ensembl-vep":"115.2"}
    lookup={r["name"]:r["version"] for r in packages}
    for k,v in expected.items():
        if lookup.get(k,"").replace("_",".")!=v.replace("_","."):raise ValueError("Unexpected installed version of "+k)
    env={**os.environ,"NXF_DISABLE_CHECK_LATEST":"true","NXF_HOME":str(cache/"validation-nxf")}
    subprocess.run([prefix/"bin/nextflow","-version"],env=env,check=True,stdout=subprocess.DEVNULL)
    subprocess.run([wrapper,"--vanilla","-e",'stopifnot(as.character(getRversion())=="4.3.3",as.character(packageVersion("fitdistrplus"))=="1.2.4")'],check=True)
    bases={k:{"file":v[0],"source":v[1],"sha256":v[2],"bytes":assets[k].stat().st_size} for k,v in items.items()}
    result={"status":"PASS","release":"1.0","commit":RELEASE,"license":"MIT","release_date":"2025-11-26","nextflow":"25.10.0","proot":"5.5.0","image":image,"public_runtimes":bases,"packages":packages,"clinical_scope":"Public control validation evaluates released software behavior. Paper-specific version was unreported."}
    a.out.write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":main()
