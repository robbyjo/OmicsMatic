"""Install/recover the unmodified sccomp 2.0.0 R source and pin the actual Linux model dependencies."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
import tarfile
import urllib.request

VERSION="2.0.0"
COMMIT="a4668822705280dfc67d029e9b1faadfe504ca00"
URL="https://bioconductor.posit.co/packages/3.21/bioc/src/contrib/sccomp_2.0.0.tar.gz"
SOURCE_SHA256="edd318c8c42c0aedbc70488e50048a1dcf92c895e3d20424ab4bedb6beccc947"
PREFIX=Path.home()/".local/opt/omicsmatic/sccomp"/VERSION
CACHE=Path.home()/".sccomp_models"/VERSION
R=PREFIX/"bin/Rscript"
MODELS=["glm_multi_beta_binomial","glm_multi_beta_binomial_generate_data","glm_multi_beta_binomial_simulate_data"]

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def save(path,record):
    path.write_text(json.dumps(record,indent=2)+"\n")

def environment():
    return dict(os.environ,PATH=str(PREFIX/"bin")+":"+os.environ["PATH"],CMDSTAN=str(PREFIX/"bin/cmdstan"),
                OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")

def main(root,mamba,lock):
    root.mkdir(mode=0o700,exist_ok=True,parents=True)
    ref=root/"refs";ref.mkdir(exist_ok=True)
    source=ref/"sccomp_2.0.0.tar.gz"
    if not source.exists():urllib.request.urlretrieve(URL,source)
    assert sha(source)==SOURCE_SHA256
    if not R.exists():
        if not lock:raise ValueError("Restore the verified linux-64.explicit and supply --lock")
        sp.run([mamba,"create","--no-rc","-y","-p",PREFIX,"--file",lock],check=True,
               env=dict(os.environ,MAMBA_ROOT_PREFIX=str(root/"mamba")))
    installed=PREFIX/"lib/R/library/sccomp"
    if not (installed/"DESCRIPTION").exists():
        sp.run([PREFIX/"bin/R","CMD","INSTALL","--no-multiarch",source],check=True,env=environment())
    with tarfile.open(source) as t:
        objects={n.split("/",1)[1]:hashlib.sha256(t.extractfile(n).read()).hexdigest()
                 for n in t.getnames() if n.startswith("sccomp/R/") or n.endswith(".stan")}
    assert len([k for k in objects if k.endswith(".stan")])==3
    meta=[json.loads(x.read_text()) for x in sorted((PREFIX/"conda-meta").glob("*.json"))]
    assert len(meta)>100
    expl=ref/"linux-64.explicit"
    expl.write_text("# platform: linux-64\n@EXPLICIT\n"+"\n".join(p["url"]+"#"+p["md5"] for p in meta)+"\n")
    if lock:assert sha(Path(lock))==sha(expl)
    for model in MODELS:
        assert sha(installed/"stan"/(model+".stan"))==objects["inst/stan/"+model+".stan"]
        if not (CACHE/(model+".rds")).exists() or not (installed/"stan"/model).exists():
            sp.run([R,"--vanilla","-e",'library(sccomp);cmdstanr::set_cmdstan_path(Sys.getenv("CMDSTAN"));sccomp:::load_model(commandArgs(TRUE)[1],force=TRUE,threads=2)',model],
                   env=environment(),check=True,cwd=root)
    reported=sp.check_output([R,"--vanilla","-e",'cat(as.character(packageVersion("sccomp")))'],env=environment(),text=True).strip()
    assert reported==VERSION
    named={p["name"]:p for p in meta}
    refs=[(source,URL)]
    for pkg in ("cmdstan","r-cmdstanr","r-instantiate"):
        v=named[pkg];path=ref/v["url"].split("/")[-1]
        if not path.exists():urllib.request.urlretrieve(v["url"],path)
        assert sha(path)==v["sha256"]
        refs.append((path,v["url"]))
    refs.append((expl,"Generated from confirmed Linux conda-meta URLs and MD5 hashes"))
    save(ref/"sources.json",[dict(filename=p.name,source=u,bytes=p.stat().st_size,sha256=sha(p)) for p,u in refs])
    save(root/"ORIGINAL-RUNTIME.json",dict(status="PASS",version=reported,license="GPL-3",source=URL,
         commit=COMMIT,source_date="2025-04-15",source_sha256=sha(source),original_source_file_sha256=objects,
         package_versions={k:named[k]["version"] for k in ("r-base","cmdstan","r-cmdstanr","r-instantiate","r-posterior","bioconductor-singlecellexperiment")},
         linux_dependency_count=len(meta),linux_explicit_sha256=sha(expl),
         compiled_elf_sha256={n:sha(installed/"stan"/n) for n in MODELS},original_model_cache="$HOME/.sccomp_models/2.0.0",
         runtime="$HOME/.local/opt/omicsmatic/sccomp/2.0.0",paper_version="P228 did not report an exact release. The stable 3.21 release is an independent comparator."))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("--mamba",default="micromamba");p.add_argument("--lock")
    v=p.parse_args();main(v.root,v.mamba,v.lock)
