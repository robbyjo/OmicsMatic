"""Independently call SEAK's complete alternative-model API on its original PLINK controls."""
import argparse
import json
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from scipy.linalg import eigh
from seak import scoretest


def read(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip")


def matrix(frame, ids, names):
    return frame.set_index("sample_id").loc[ids, list(names)].to_numpy(dtype=np.float64)


def collect(d, trait, kernel, mode, kinship):
    s = read(d / "samples.tsv")
    y = s.phenotype.to_numpy(dtype=float)[:, None]
    samples = s.sample_id.tolist()
    cov = s[["cov1", "cov2"]].to_numpy(dtype=float)
    score = read(d / "scores.tsv")
    cond = read(d / "condition.tsv")
    map_c = read(d / "condition-sets.tsv")
    weights = read(d / "sets.tsv")
    K = matrix(read(d / "kinship.tsv"), samples, samples) if kinship else None
    results = {}
    for set_id in weights.set_id.unique():
        selected = weights.loc[weights.set_id == set_id]
        G = matrix(score, samples, selected.feature_id) * selected.weight.values
        if kernel == "burden":
            G = G.sum(axis=1, keepdims=True)
        features = map_c.loc[map_c.set_id == set_id].feature_id.tolist()
        G2 = matrix(cond, samples, features) if mode != "none" and features else None
        x = np.column_stack((cov, G2)) if mode == "covariate" and G2 is not None else cov
        if kinship:
            model = scoretest.Scoretest2K(y, x, K0=K.copy())
        elif trait == "quantitative":
            model = scoretest.ScoretestNoK(y, x)
        else:
            model = scoretest.ScoretestLogit(y, x)
        conditioned = G2 if mode == "g2" else None
        Q, GPG = model._score(G) if conditioned is None else model._score_conditional(G, conditioned)
        p_davies = float(model.pv_alt_model(G, G2=conditioned, method="davies"))
        p_saddle = float(model.pv_alt_model(G, G2=conditioned, method="saddle"))
        result = {"statistic": float(Q), "eigenvalues": eigh(GPG, eigvals_only=True).tolist(),
                  "davies": p_davies, "saddle": p_saddle, "auto": p_saddle if p_davies < 0 else p_davies}
        if isinstance(model, scoretest.ScoretestNoK) and G.shape[1] == 1 and conditioned is None:
            coef = model.coef(G)
            result.update(beta=float(coef["beta"][0, 0]), variance=float(coef["var_beta"][0, 0]))
        results[set_id] = result
    return results


def main(root, out):
    out_data = {}
    for trait in ("quantitative", "binary"):
        for kinship in ([False, True] if trait == "quantitative" else [False]):
            for mode in (["none", "covariate", "g2"] if trait == "quantitative" else ["none", "covariate"]):
                for kernel in ("linear", "burden"):
                    key = ".".join([trait, "kinship" if kinship else "fixed", mode, kernel])
                    out_data[key] = collect(root / trait, trait, kernel, mode, kinship)
    out.write_text(json.dumps(out_data, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixtures", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    main(args.fixtures, args.out)
