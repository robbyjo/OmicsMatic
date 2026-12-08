"""Restore/document the original 1.4.2 runtime and the published human input provenance."""
from pathlib import Path
import hashlib
import json
import os
import shutil
import subprocess as sp
import sys
import tarfile
import urllib.request as http
from concurrent.futures import ThreadPoolExecutor
PIN="fcb2bbcba74ce96e0c8a0ab7efc24996846ee700"
OLD="e666e2db90f3f9b9b977e2ba12c029cb9353b9d2"
PREFIX=Path.home()/".local/opt/omicsmatic/numbat/1.4.2"
R=PREFIX/"bin/Rscript"
BASE="https://raw.githubusercontent.com/kharchenkolab/numbat/"+OLD+"/data/"
def save(p,x):p.write_text(json.dumps(x,indent=2)+"\n")
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def fetch(p,url):
    if not p.exists():http.urlretrieve(url,p)
    return p
def main(root,mamba):
    root.mkdir(mode=0o700,parents=True,exist_ok=True)
    d=root/"data";d.mkdir(exist_ok=True)
    refs=root/"refs";refs.mkdir(exist_ok=True)
    for n in ["count_mat_ATC2.rda","df_allele_ATC2.rda","genetic_map_hg38.rda"]:fetch(d/n,BASE+n)
    if not R.exists():
        PREFIX.parent.mkdir(parents=True,exist_ok=True)
        sp.run([mamba,"create","-y","--no-rc","--override-channels","--channel-priority","strict","-c","conda-forge","-c","bioconda","-p",PREFIX,"r-numbat=1.4.2"],
            env=dict(os.environ,MAMBA_ROOT_PREFIX=str(root/"mamba")),check=True)
    pkgs=[json.loads(p.read_text()) for p in sorted((PREFIX/"conda-meta").glob("*.json"))]
    installed=next(x for x in pkgs if x["name"]=="r-numbat")
    assert installed["version"]=="1.4.2" and installed["license"]=="MIT"
    lock=refs/"linux-64.explicit"
    lock.write_text("# platform: linux-64\n@EXPLICIT\n"+"\n".join(x["url"]+"#"+x["md5"] for x in pkgs)+"\n")
    assets={"upstream-"+PIN+".tar.gz":"https://codeload.github.com/kharchenkolab/numbat/tar.gz/"+PIN,
            "numbat_1.4.2.tar.gz":"https://cran.r-project.org/src/contrib/Archive/numbat/numbat_1.4.2.tar.gz",
            installed["fn"]:installed["url"]}
    with ThreadPoolExecutor(3) as ex:list(ex.map(lambda x:fetch(refs/x[0],x[1]),assets.items()))
    assert sha(refs/installed["fn"])==installed["sha256"]
    upstream=refs/next(k for k in assets if k.startswith("upstream"))
    legacy=d/"genetic_map_hg38.rda"
    with tarfile.open(upstream) as tagged,tarfile.open(refs/"numbat_1.4.2.tar.gz") as cran:
        rr=[x for x in tagged.getnames() if "/R/" in x and x.endswith(".R")]
        src_hash={}
        same=[]
        for name in rr:
            n=Path(name).name;b=tagged.extractfile(name).read()
            src_hash[n]=hashlib.sha256(b).hexdigest()
            same.append(cran.extractfile("numbat/R/"+n).read()==b)
        desc=tagged.extractfile("numbat-"+PIN+"/DESCRIPTION").read().decode()
        assert "License: MIT + file LICENSE" in desc
    runtime_out=sp.check_output([R,"--vanilla","-e",'suppressPackageStartupMessages(library(numbat)); cat(R.version.string,"\\n");for(k in c("numbat","hahmmr","scistreer","ggtree","igraph","Matrix","data.table")) cat(k,as.character(packageVersion(k)),"\\n")'],text=True).splitlines()
    out=dict(status="PASS",package="numbat",version="1.4.2",github_commit=PIN,license="MIT",bioconda_build=installed["build"],runtime_package_sha256=installed["sha256"],
        install="$HOME/.local/opt/omicsmatic/numbat/1.4.2",R_and_dependencies=[x.strip() for x in runtime_out],explicit_dependencies=len(pkgs),
        sources=assets,source_file_sha256=src_hash,tagged_R_files=len(rr),identical_CRAN_R_files=sum(same),
        old_data_commit=OLD,empirical_files=[dict(source=BASE+n,sha256=sha(d/n),bytes=(d/n).stat().st_size) for n in ["count_mat_ATC2.rda","df_allele_ATC2.rda"]],
        reference_map_sha256=sha(legacy),paper_scope="P117 states Numbat (2.6). No matching original tag or CRAN release was identified. This is an independently identified and executed 1.4.2 workflow.")
    save(root/"ORIGINAL-RUNTIME.json",out)
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),sys.argv[2] if len(sys.argv)>2 else "micromamba")
