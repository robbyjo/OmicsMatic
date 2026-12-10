"""Execute both authenticated paper-author writer functions with their original dependencies."""
import argparse
import ast
import hashlib
import json
import logging
import pickle
import shutil
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace
from typing import Optional, Tuple

import numpy as np
import pandas as pd
import pyranges as pr
import zarr
from bgen import BgenWriter
from tqdm import trange

SOURCES = {"july":"b5e6e4f2812317fe9736233af6e6d279d1a98aec1574fb05043e6ff789aa818c",
           "september":"ffc2efb78aa7be0ad3c9ac171ec02af8be672e95e2e2c1b52d205a4abe8e31b4"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def joint_layout(control):
    joint = control / "july"
    if not joint.exists():
        joint.mkdir()
        for name in ["burdens.zarr", "genes.npy", "sample_ids.zarr", "x.zarr", "y.zarr"]:
            source = control / ("xy" if name in ("x.zarr", "y.zarr") else "") / name
            if source.is_dir():
                shutil.copytree(source, joint / name)
            else:
                shutil.copy2(source, joint / name)
    return joint


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--control", type=Path, required=True)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--snapshot", choices=list(SOURCES), required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if sha(a.source) != SOURCES[a.snapshot]:
        raise ValueError("Source snapshot mismatch")
    a.out.mkdir(parents=True, exist_ok=False)
    source = a.source.read_text()
    func, = [f for f in ast.parse(source).body if getattr(f, "name", "") == "make_regenie_input_"]
    ns = dict(globals(),logger=logging.getLogger("study-original"))
    exec(compile(ast.Module([func],type_ignores=[]),str(a.source),"exec"),ns)
    converter = ns["make_regenie_input_"]
    d = a.control
    # The unmodified covariate writer opens a trusted dataset-object pickle solely to read its names.
    # Generate this placeholder locally rather than opening any downloaded serialized Python object.
    dataset = a.out / "placeholder-names.pkl"
    dataset.write_bytes(pickle.dumps(SimpleNamespace(x_phenotypes=["placeholder"])))
    original = a.snapshot == "july"
    aligned = joint_layout(d) if original else d / "xy"
    files = {}
    for label,idx in [("beta25",0),("unweighted",1),("average",-1)]:
        out = a.out / label
        out.mkdir()
        kwargs = dict(debug=False, skip_covariates=False, skip_phenotypes=False, skip_burdens=False,
                      repeat=idx, average_repeats=idx==-1, phenotype=(("placeholder",dataset,aligned),),
                      sample_file=out/"data.sample",covariate_file=out/"covariates.txt",
                      phenotype_file=out/"phenotypes.txt",bgen=out/"data.bgen",gtf=d/"references/genes.gtf")
        if original:
            kwargs.update(skip_samples=False,gene_file=d/"gene-metadata.parquet")
        else:
            kwargs.update(burdens_genes_samples=(d/"burdens.zarr",d/"genes.npy",d/"sample_ids.zarr"),
                          gene_metadata_file=d/"gene-metadata.parquet")
        converter(**kwargs)
        ids = zarr.load(str(d/"sample_ids.zarr")).tolist()
        sample_lines = (out/"data.sample").read_text().splitlines()
        assert sample_lines == ["ID_1 ID_2","0 0"] + [f"{i} {i}" for i in ids]
        xy_ids = ids if original else ids[::-1]
        for name in ["covariates.txt","phenotypes.txt"]:
            assert [line.split()[:2] for line in (out/name).read_text().splitlines()[1:]] == [[s,s] for s in xy_ids]
        files[label]={f.name:{"sha256":sha(f),"bytes":f.stat().st_size} for f in sorted(out.iterdir())}
    r=dict(snapshot=a.snapshot,bgen_version=version("bgen"),source_sha256=sha(a.source),
           exact_function_sha256=hashlib.sha256(ast.get_source_segment(source,func).encode()).hexdigest(),
           original_covariate_and_phenotype_ids_checked=True,original_sample_sidecar_all_rows_checked=True,files=files)
    (a.out/"receipt.json").write_text(json.dumps(r,indent=2)+"\n")


if __name__ == "__main__":
    main()
