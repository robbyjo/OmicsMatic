"""Restore P093 source and the two author-released lung inputs to a private workspace.

A preexisting official runtime and its ontology, recorded in ORIGINAL-REFERENCES.json,
are required for the original algorithms. Re-running this script verifies existing
files. The upstream executed notebooks and original matrices stay in the supplied
local directory.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile

import requests
from study_sources import BOOKS, GITLINK, REPRO, gitblob


def fetch(url, dest, gitsha=None, sha256=None):
    dest.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    def check(p):
        data=p.read_bytes()
        return (gitsha is None or gitblob(data)==gitsha) and (sha256 is None or hashlib.sha256(data).hexdigest()==sha256)
    if dest.exists():
        if not (gitsha or sha256) or not check(dest):
            raise ValueError("Cannot verify existing file "+str(dest))
        return
    with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as f:
        tmp=Path(f.name)
    try:
        with requests.get(url,stream=True,timeout=90) as response, tmp.open("wb") as f:
            response.raise_for_status()
            for block in response.iter_content(1<<20):f.write(block)
        if not check(tmp):raise ValueError("Source digest mismatch: "+url)
        os.link(tmp,dest)
    finally:
        tmp.unlink()


def restore(stage, manifest):
    src=json.loads(manifest.read_bytes())
    assert src["reproducibility_commit"]==REPRO and src["notebook_import_gitlink"]==GITLINK
    git="https://raw.githubusercontent.com/YosefLab/"
    api="https://api.github.com/repos/YosefLab/"
    def tree(repo,commit):
        r=requests.get(api+repo+"/git/trees/"+commit,params={"recursive":1},timeout=60)
        r.raise_for_status();z=r.json()
        assert z["sha"]==commit and not z["truncated"]
        return {e["path"]:e for e in z["tree"]}
    linked=tree("PopV",GITLINK)
    notebook=tree("popv-reproducibility",REPRO)
    assert notebook["PopV"]["sha"]==GITLINK
    for alias,name in BOOKS.items():
        fetch(git+"popv-reproducibility/"+REPRO+"/"+name,stage/"private"/(alias+".ipynb"),notebook[name]["sha"],src["public_executed_notebooks"][name]["sha256"])
    for p in ["dataset/test/lca_subset.h5ad","dataset/test/ts_lung_subset.h5ad"]:
        fetch(git+"PopV/"+GITLINK+"/"+p,stage/"private"/Path(p).name,linked[p]["sha"])
    for p in linked:
        if (p.startswith("popv/") and p.endswith(".py")) or p in ("pyproject.toml","tests/core/test_models.py","LICENSE","ontology/cl.obo","ontology/cl.ontology","ontology/cl.ontology.nlp.emb"):
            fetch(git+"PopV/"+GITLINK+"/"+p,stage/"refs/gitlink"/p,linked[p]["sha"])
    fetch(git+"popv-reproducibility/"+REPRO+"/reproducibility.yml",stage/"refs/reproducibility.yml",notebook["reproducibility.yml"]["sha"])


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("private_stage",type=Path)
    ap.add_argument("study_sources_receipt",type=Path)
    a=ap.parse_args()
    os.umask(0o077)
    restore(a.private_stage,a.study_sources_receipt)
