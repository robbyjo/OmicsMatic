#!/usr/bin/env python3
"""Compare the v1.0.2 threshold API with v2.0a0 on the same complete, real donor topic matrices."""

import argparse
import importlib.metadata
import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
from pycisTopic.topic_binarization import binarize_topics

from study_model import numeric, sha, table


def check(direct):
    version = importlib.metadata.version("pycisTopic")
    if version != "1.0.2":
        raise ValueError(f"Expected pycisTopic 1.0.2, found {version}")
    axes = {}
    for target, method in (("region", "otsu"), ("cell", "li")):
        path = direct / (target + "-weights.tsv")
        weights = pd.read_csv(path, sep="\t", index_col=0, float_precision="round_trip")
        fields = (
            {"topic_region": weights}
            if target == "region"
            else {"cell_topic": weights.T}
        )
        fields["topic_ass"] = pd.DataFrame(index=range(len(weights.columns)))
        obj = SimpleNamespace(selected_model=SimpleNamespace(**fields))
        original = binarize_topics(
            obj,
            target=target,
            method=method,
            smooth_topics=True,
            nbins=100,
            ntop=3000 if target == "region" else 2000,
            plot=False,
        )
        frames = [
            pd.DataFrame(
                {"topic": k, "feature": frame.index, "score": frame[k].to_numpy()}
            )
            for k, frame in original.items()
        ]
        actual = pd.concat(frames).set_index(["topic", "feature"]).sort_index()
        reference = table(direct / (target + "-members.tsv"), ["topic", "feature"])
        common = actual.index.intersection(reference.index)
        axes[target] = {
            "method": method,
            "weight_sha256": sha(path),
            "members_v1_0_2": len(actual),
            "members_v2_0a0": len(reference),
            "only_v1_0_2": len(actual.index.difference(reference.index)),
            "only_v2_0a0": len(reference.index.difference(actual.index)),
            "common_scores": numeric(reference.loc[common], actual.loc[common]),
        }
    return {
        "weights_from": "direct v2.0a0 MALLET donor fit",
        "threshold_reference": version,
        "axes": axes,
        "scope": "The two implementations received identical, complete donor model weights. The historical authors' weights and installed version were unavailable.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("direct", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.write_text(
        json.dumps(check(args.direct), indent=2, allow_nan=False) + "\n"
    )
