"""Run the two public release APIs directly, independently of the OmicsMatic workflow."""
import argparse
import os
from pathlib import Path
import shutil

for key in ("OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS", "RAYON_NUM_THREADS", "POLARS_MAX_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import anndata
import numpy as np
import pandas as pd
import snapatac2 as snap
from importlib.metadata import version


def get_data(edition, inputs, dest, count, tsse):
    sizes = dict((k, int(v)) for k,v in (x.split("\t") for x in (inputs / "chrom.sizes").read_text().splitlines()))
    if edition == "2.4.0":
        return snap.pp.import_data(inputs / "fragments.tsv", file=dest, gene_anno=inputs / "genes.gff3", chrom_size=sizes,
             min_num_fragments=count, min_tsse=tsse, sorted_by_barcode=False, shift_left=0, shift_right=0, n_jobs=1)
    return snap.pp.import_data(str(inputs / "fragments.tsv"), str(inputs / "genes.gff3"), sizes, output=str(dest),
             min_num_fragments=count, min_tsse=tsse, sorted_by_barcode=False, n_jobs=1)


def main(edition, inputs, out):
    if version("snapatac2") != edition:
        raise ValueError("Select the intended original interpreter.")
    out.mkdir(exist_ok=False, parents=True)
    raw = get_data(edition, inputs, out / "raw.h5ad", 0, 0)
    frame = pd.DataFrame({col: np.asarray(raw.obs[col]) for col in ("n_fragment", "tsse", "frac_dup", "frac_mito")})
    frame.index = list(raw.obs_names)
    frame.index.name = "barcode"
    mask = snap.pp.filter_cells(raw, min_counts=500, min_tsse=5, inplace=False)
    if edition == "2.4.0":
        passed = np.asarray(mask, dtype=bool)
        raw.close()
    else:
        passed = frame.index.isin(mask.obs_names)
        raw.file.close()
    frame["keep"] = passed
    frame.sort_index().to_csv(out / "qc-original.tsv", sep="\t", float_format="%.17g")
    # Independently admit the retained cells in Rust and operate on that file.
    data = get_data(edition, inputs, out / "retained.h5ad", 500, 5)
    labels = list(data.obs_names)
    if set(labels) != set(frame.index[passed]):
        raise ValueError("The source import thresholds and filter_cells returned different barcode membership.")
    if edition == "2.4.0":
        data.close()
    else:
        data.file.close()
    tiled = out / "tiles.h5ad"
    shutil.copyfile(out / "retained.h5ad", tiled)
    if edition == "2.4.0":
        data = snap.read(tiled, backed="r+")
        snap.pp.add_tile_matrix(data, bin_size=500, exclude_chroms=["chrM", "M", "chrUn*"], inplace=True, n_jobs=1)
        snap.pp.select_features(data, n_features=99_999_999, filter_lower_quantile=0.005,
                                filter_upper_quantile=0.005, blacklist=inputs / "blacklist.bed",
                                max_iter=1, inplace=True, n_jobs=1)
        snap.pp.scrublet(data, features="selected", expected_doublet_rate=0.08, random_state=0, n_jobs=1)
        d = pd.DataFrame({col: np.asarray(data.obs[col]) for col in ("doublet_score", "doublet_probability")})
        d.index = list(data.obs_names)
        d.index.name = "barcode"
        d["called_probability"] = ~(np.asarray(snap.pp.filter_doublets(data, probability_threshold=.5,
                                              score_threshold=None, inplace=False, n_jobs=1), dtype=bool))
        d["called_score"] = ~(np.asarray(snap.pp.filter_doublets(data, probability_threshold=None,
                                        score_threshold=.1, inplace=False, n_jobs=1), dtype=bool))
        d.sort_index().to_csv(out / "doublets-original.tsv", sep="\t", float_format="%.17g")
        data.close()
    else:
        data = anndata.read_h5ad(tiled, backed="r+")
        snap.pp.make_tile_matrix(data, bin_size=500, n_jobs=1)
        data.file.close()


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("version", choices=["1.99.99.3", "2.4.0"])
    p.add_argument("input", type=Path)
    p.add_argument("out", type=Path)
    a=p.parse_args()
    main(a.version, a.input, a.out)
