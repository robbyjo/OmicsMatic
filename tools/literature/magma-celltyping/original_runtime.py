"""Verify the qualified MAGMA.Celltyping R program, scientific source pins, and private restore."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from original_install import BINARY, BINARY_ARCHIVE, BINARY_URL, EWCE, PACKAGE
from original_references import ARCHIVES, sha


def inspect(runtime):
    code = """
stopifnot(packageVersion("MAGMA.Celltyping")=="2.0.15",packageVersion("EWCE")=="1.16.0")
d <- as.data.frame(installed.packages(lib.loc=Sys.getenv("R_LIBS_USER")))
cat(R.version.string,"\\n",sep="")
for(i in seq_len(nrow(d))) cat(d$Package[i],d$Version[i],"\\n",sep="\\t")
"""
    env = dict(os.environ, R_LIBS_USER=str(runtime/"Rlib"))
    info = subprocess.check_output(["Rscript","--vanilla","-e",code],text=True,env=env).splitlines()
    version = subprocess.check_output([str(runtime/"bin/magma"),"--version"],text=True).strip()
    if sha(runtime/"bin/magma") != BINARY or version!="MAGMA version: v1.10 (linux/s)":
        raise ValueError("The private original MAGMA executable differs")
    return dict(r_version=info[0], private_r_packages=dict(line.strip().split("\t") for line in info[1:]),
                magma_version=version, magma_binary_sha256=BINARY)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch",type=Path,required=True)
    p.add_argument("--runtime",type=Path,required=True)
    p.add_argument("--restored-runtime",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    root=args.scratch.resolve(); rt=args.runtime.resolve(); fresh=args.restored_runtime.resolve()
    for name,(expected,_) in ARCHIVES.items():
        if sha(root/name)!=expected: raise ValueError("Incorrect source: "+name)
    if sha(root/"magma_v1.10_static.zip")!=BINARY_ARCHIVE: raise ValueError("Unverified private archive")
    a,b=inspect(rt),inspect(fresh)
    if a!=b: raise ValueError("Fresh restore disagrees with live private deployment")
    src=root/PACKAGE.removesuffix(".tar.gz")
    source_files={p.relative_to(src).as_posix():sha(p) for p in sorted((src/"R").glob("*")) if p.is_file()}
    data_files={p.relative_to(src).as_posix():sha(p) for folder in ["data","inst/extdata"] for p in sorted((src/folder).rglob("*")) if p.is_file()}
    for source in (rt,fresh):
        for k,value in data_files.items():
            if k.startswith("inst/extdata/") and sha(source/"Rlib/MAGMA.Celltyping"/k.removeprefix("inst/"))!=value:
                raise ValueError("Installed original example differs in "+k)
    comp=json.loads((root/"direct-receipt.json").read_bytes())
    if comp["status"]!="PASS": raise ValueError("Original direct control failed")
    row=dict(status="PASS",private_runtime=str(rt),fresh_private_restore=True,**a,
             source_commit="4e6725fe1a13a2f92836401139d9b013bc0a09f6",
             publication_date_head="db673da22b7e286fc3c362a2930bb9b034f0ef9d",
             changed_paths_since_source_pin=[".github/workflows/rworkflows.yml"],
             ewce_paper_version="1.16.0",ewce_source_sha256=ARCHIVES[EWCE][0],magma_archive_sha256=BINARY_ARCHIVE,
             private_binary_provider=BINARY_URL,source_archive_sha256=ARCHIVES[PACKAGE][0],
             r_source_files=source_files,original_example_files=data_files,
             archive_and_executable_storage="Private original provider and installed Linux runtime",
             private_dependency_receipt="ORIGINAL-DEPENDENCIES.json",source_and_data_generations="ORIGINAL-REFERENCES.json")
    with args.out.open("x") as f:
        json.dump(row,f,indent=2);f.write("\n")


if __name__=="__main__":
    main()
