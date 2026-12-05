"""Prepare the SEAK authors' published dummy PLINK fixtures for original numerical controls."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import seak


def decode(prefix):
    fam = pd.read_csv(str(prefix) + ".fam", sep=r"\s+", header=None)
    bim = pd.read_csv(str(prefix) + ".bim", sep=r"\s+", header=None)
    data = (prefix.parent / (prefix.name + ".bed")).read_bytes()
    if data[:3] != b"\x6c\x1b\x01":
        raise ValueError("Expected an SNP-major PLINK BED file.")
    packed = np.frombuffer(data[3:], dtype="u1").reshape(len(bim), (len(fam) + 3) // 4)
    lanes = ((packed[:, :, None] >> (2 * np.arange(4))) & 3).reshape(len(bim), -1)[:, :len(fam)]
    # Allele count of BIM column 6. Exclude entire columns with author-missing genotypes.
    codes = np.array([0.0, np.nan, 1.0, 2.0])
    return fam.iloc[:, 1].astype(str).tolist(), bim.iloc[:, 1].astype(str).tolist(), codes[lanes].T


def write_table(path, frame):
    frame.to_csv(path, index=False, sep="\t", float_format="%.17g", na_rep="NA")


def main(out):
    from importlib.util import find_spec
    src = Path(find_spec("seak").origin).parent / "data"
    cov = pd.read_csv(src / "dummy_covariates_fixed.csv").set_index("IID")
    ids_k, _, bg = decode(src / "full_rank_background_kernel")
    bg = np.where(np.isfinite(bg), bg, np.nanmean(bg, axis=0))
    bg -= bg.mean(axis=0)
    for mode, origin in (("quantitative", "continuous"), ("binary", "logit")):
        d = out / mode
        d.mkdir(parents=True)
        ids, cols, G = decode(src / ("full_rank_" + origin))
        used = np.flatnonzero(np.isfinite(G).all(axis=0) & (G.std(axis=0) > 0))[:9]
        if len(used) < 9:
            raise ValueError("Expected nine complete variable SNPs.")
        selected = [cols[i] for i in used]
        cases = cov.loc[ids]
        y = cases["pheno_full_rank_" + origin].to_numpy(copy=True)
        if mode == "binary" and set(y) == {1, 2}:
            y -= 1
        S = pd.DataFrame({"sample_id": ids, "phenotype": y, "cov1": cases.cov1.values, "cov2": cases.cov2.values})
        write_table(d / "samples.tsv", S)
        scores = pd.DataFrame(G[:, used[:6]], columns=selected[:6])
        scores.insert(0, "sample_id", ids)
        write_table(d / "scores.tsv", scores.iloc[::-1])
        cond = pd.DataFrame(G[:, used[6:9]], columns=selected[6:9])
        cond.insert(0, "sample_id", ids)
        write_table(d / "condition.tsv", cond)
        rows = [("one", selected[0], 1.0),
                ("pair", selected[1], 1.0), ("pair", selected[2], 1.0),
                ("weighted", selected[3], 0.5), ("weighted", selected[4], 1.5), ("weighted", selected[5], -0.75)]
        write_table(d / "sets.tsv", pd.DataFrame(rows, columns=["set_id", "feature_id", "weight"]))
        write_table(d / "condition-sets.tsv", pd.DataFrame([("pair", selected[6]), ("weighted", selected[7]),
                                                            ("weighted", selected[8])], columns=["set_id", "feature_id"]))
        if mode == "quantitative":
            aligned = bg[[ids_k.index(i) for i in ids]]
            K = aligned @ aligned.T / aligned.shape[1]
            kinship = pd.DataFrame(K, columns=ids)
            kinship.insert(0, "sample_id", ids)
            write_table(d / "kinship.tsv", kinship)
    print("Prepared both original dummy genotype panels.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
