# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate deterministic, participant-free PCR transport fixtures and original score-table oracles."""
import argparse
import json
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
from scib_metrics import pcr_comparison
from scib_metrics.benchmark import Benchmarker
from scib_metrics.utils import principal_component_regression


def transport(folder, name, values, ids):
    columns = ["d%d" % i for i in range(values.shape[1])]
    table = pd.DataFrame(values.astype("float32"), index=ids, columns=columns).rename_axis("cell")
    file = folder / (name + ".tsv")
    table.to_csv(file, sep="\t")
    return pd.read_csv(file, sep="\t", index_col=0, float_precision="round_trip").to_numpy()


def numeric(value):
    if np.isnan(value):
        return "NaN"
    if np.isinf(value):
        return str(value)
    return float(value)


def record(case, pre, post, covariate, components, scale):
    opts = {"categorical": True}
    if components is not None:
        opts["n_components"] = components
    result = {"case": case, "components": components, "scale": scale}
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter("always")
        try:
            result["pre_pcr"] = numeric(principal_component_regression(pre, covariate, **opts))
            result["post_pcr"] = numeric(principal_component_regression(post, covariate, **opts))
            result["score"] = numeric(pcr_comparison(pre, post, covariate, scale=scale, **opts))
        except (ZeroDivisionError, ValueError) as exc:
            result["error"] = type(exc).__name__ + ": " + str(exc)
        result["warnings"] = list(dict.fromkeys(str(w.message) for w in messages if not issubclass(w.category, DeprecationWarning)))
    return result


def aggregates(out):
    families = ["Bio conservation"] * 3 + ["Batch correction"] * 2
    metric_ids = ["silhouette_label", "isolated_labels", "clisi_knn", "silhouette_batch", "graph_connectivity"]
    matrices = [("mixed", ["A", "B", "C"], [[1.,2,5],[None,2,1],[3.,2,None],[0.,2,.3],[None,None,None]]),
                ("single", ["A"], [[.2],[.7],[.3],[None],[.6]])]
    for name, columns, values in matrices:
        # Only the original result-table transformation is under test in these cases.
        bm = object.__new__(Benchmarker)
        bm._results = pd.DataFrame(values, index=metric_ids, columns=columns)
        bm._results["Metric Type"] = families
        for scaled, suffix in ((False, "raw"), (True, "scaled")):
            result = bm.get_results(min_max_scale=scaled)
            result.to_csv(out / f"aggregate-{name}-{suffix}.tsv", sep="\t", na_rep="NA", index_label="Embedding")


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(742)
    n = 84
    groups = np.arange(n) % 3
    x = rng.normal(size=(n, 6))
    pre = x + rng.normal(size=(3, 6))[groups]
    post = x + 0.09 * rng.normal(size=(3, 6))[groups]
    cases = [("usual", pre, post, groups), ("reversed", post, pre, groups), ("same", pre, pre, groups),
             ("constant_pre", np.ones_like(pre), post, groups), ("constant_post", pre, np.ones_like(post), groups),
             ("one_batch", pre, post, np.zeros_like(groups)),
             ("zero_baseline", np.tile(rng.normal(size=(28, 6)), (3, 1)), post, np.repeat([0,1,2], 28))]
    ids = ["i%03d" % i for i in range(n)]
    results = []
    for name, before, after, batch in cases:
        before = transport(out, name + "-pre", before, ids)
        after = transport(out, name + "-post", after, ids)
        covariate = np.array(["batch%d" % v for v in batch])
        pd.DataFrame({"cell": ids, "batch": covariate}).to_csv(out / (name + "-metadata.tsv"), sep="\t", index=False)
        for k in (None, 2):
            for scale in (False, True):
                results.append(record(name, before, after, covariate, k, scale))
    (out / "pcr.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    # The balanced 84-row case is near zero in float32; these four rows produce exact zero.
    before = np.array([[-1.],[1.],[-1.],[1.]])
    batch = np.array(["A", "A", "B", "B"])
    after = before + (batch == "B")[:, None]
    short_ids = ["i%d" % i for i in range(len(batch))]
    pre = transport(out, "exact_zero-pre", before, short_ids)
    post = transport(out, "exact_zero-post", after, short_ids)
    pd.DataFrame({"cell": short_ids, "batch": batch}).to_csv(out / "exact_zero-metadata.tsv", sep="\t", index=False)
    exact = record("exact_zero", pre, post, batch, 1, True)
    (out / "exact_zero.json").write_text(json.dumps(exact, indent=2, allow_nan=False) + "\n")
    aggregates(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    main(parser.parse_args().directory)
