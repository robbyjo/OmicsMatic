"""Invoke the unmodified gsMap 1.73.8 regional Cauchy routine on supplied section pairs."""
import argparse
import hashlib
import importlib.metadata
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from gsMap import cauchy_combination_test, config

COMMIT = "7fbdcf80cb3e35a341cf1a955bb4809f3e5e6e02"
WHEEL_SHA256 = "2c2c0eab82ad0cf69d55373b62656a7232c33215580f5fe3abc62a4917e32837"
SOURCE_SHA256 = {"gsMap/cauchy_combination_test.py": "4a2532a892abe004c5b5182c084278de3a067126a008e9e7bab901d45950881e",
                 "gsMap/config.py": "2773a059fd59039a23e08c5e0a6f3385c2e69d5637133f3e95d2693a7b6e1493"}


def verify_source():
    package = importlib.metadata.distribution("gsmap")
    if package.version != "1.73.8":
        raise ValueError("The original gsMap 1.73.8 package is required")
    for name, expected in SOURCE_SHA256.items():
        actual = hashlib.sha256(package.locate_file(name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError("Changed gsMap source: " + name)


def aggregate(sections, annotation, workdir, out):
    verify_source()
    workdir = Path(workdir).resolve()
    out = Path(out).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    if any(workdir.iterdir()) or out.exists():
        raise ValueError("Supply an empty work directory and a new result path")
    names = []
    for i, (ldsc, obs) in enumerate(sections, 1):
        ldsc, obs = Path(ldsc).resolve(strict=True), Path(obs).resolve(strict=True)
        section = "section_" + str(i)
        names.append(section)
        base = workdir / section
        h5ad = base / "find_latent_representations" / (section + "_add_latent.h5ad")
        h5ad.parent.mkdir(parents=True)
        if obs.suffix == ".h5ad":
            h5ad.symlink_to(obs)
        else:
            table = pd.read_csv(obs, sep="\t", keep_default_na=False, dtype=str)
            index = "spot" if "spot" in table else "obs_id"
            table = table.set_index(index)[[annotation]]
            # Preserve named panel categories such as 'n/a'. Empty cells are missing.
            table[annotation] = pd.Categorical(table[annotation].replace("", None))
            anndata.AnnData(X=np.zeros((len(table), 0), dtype="float32"), obs=table).write_h5ad(h5ad)
        lds = base / "spatial_ldsc" / (section + "_qualification.csv.gz")
        lds.parent.mkdir()
        lds.symlink_to(ldsc)
    settings = config.CauchyCombinationConfig(workdir=str(workdir), sample_name=None,
                                              sample_name_list=names, annotation=annotation,
                                              trait_name="qualification", output_file=str(out))
    return cauchy_combination_test.run_Cauchy_combination(settings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--section", nargs=2, action="append", required=True, metavar=("LDSC_GZ", "OBS"))
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--workdir", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    aggregate(args.section, args.annotation, args.workdir, args.out)
