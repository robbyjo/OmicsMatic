#!/usr/bin/env python3
"""Compare one real P008 donor/tissue fit and both paper binarizations to direct original pycisTopic."""

import argparse
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def labels(path, region=False):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as stream:
        rows = [line.rstrip("\r\n").split("\t") for line in stream]
    return [f"{x[0]}:{x[1]}-{x[2]}" if region and len(x) >= 3 else x[0] for x in rows]


def original(args):
    from pycisTopic.cistopic_class import create_cistopic_object
    from pycisTopic.lda_models import run_cgs_models_mallet
    from pycisTopic.topic_binarization import binarize_topics

    args.out.mkdir(parents=True, exist_ok=False)
    work = args.out / "mallet"
    work.mkdir()
    matrix = mmread(args.matrix).tocsr().astype(np.int32)
    source = create_cistopic_object(
        matrix,
        cell_names=labels(args.cells),
        region_names=labels(args.regions, True),
        tag_cells=False,
        is_acc=1,
        project="P008",
    )
    (model,) = run_cgs_models_mallet(
        source,
        [args.topics],
        n_cpu=1,
        n_iter=150,
        random_state=555,
        alpha=50,
        alpha_by_topic=True,
        eta=0.1,
        eta_by_topic=False,
        tmp_path=str(work.resolve()),
        mallet_path=str(args.mallet.resolve()),
        reuse_corpus=False,
    )
    source.add_LDA_model(model)
    model.metrics.to_csv(args.out / "metrics.tsv", sep="\t", float_format="%.17g")
    for axis, weights, method in [
        ("region", model.topic_region, "otsu"),
        ("cell", model.cell_topic.T, "li"),
    ]:
        weights.to_csv(
            args.out / (axis + "-weights.tsv"), sep="\t", float_format="%.17g"
        )
        sets = binarize_topics(
            source,
            target=axis,
            method=method,
            smooth_topics=True,
            ntop=3000 if axis == "region" else 2000,
            nbins=100,
            plot=False,
        )
        blocks = []
        for topic, frame in sets.items():
            blocks.append(
                pd.DataFrame(
                    {
                        "topic": topic,
                        "feature": frame.index,
                        "score": frame[topic].to_numpy(),
                    }
                )
            )
        pd.concat(blocks, ignore_index=True).to_csv(
            args.out / (axis + "-members.tsv"),
            sep="\t",
            index=False,
            float_format="%.17g",
        )


def run(args):
    args.out.mkdir(parents=True, exist_ok=False)
    base = [str(args.java), "-Xmx16g", "-jar", str(args.jar.resolve()), "pycistopic"]

    def execute(op, options, dest):
        command = [*base, op]
        for key, value in options.items():
            command.extend(["--" + key, str(value)])
        command.extend(["--out", str(dest.resolve())])
        with (args.out / (dest.name + ".log")).open("w") as stream:
            subprocess.run(command, check=True, stdout=stream, stderr=subprocess.STDOUT)

    fit_out = args.out / "fit"
    execute(
        "fit",
        {
            "matrix": args.matrix.resolve(),
            "regions": args.regions.resolve(),
            "cells": args.cells.resolve(),
            "python": args.python.absolute(),
            "mallet": args.mallet.resolve(),
            "backend": "mallet",
            "iterations": 150,
            "seed": 555,
            "workers": 1,
            "alpha": 50,
            "eta": 0.1,
            "alpha-by-topic": "true",
            "eta-by-topic": "false",
            "topics": args.topics,
            "select": args.topics,
        },
        fit_out,
    )
    location = fit_out / "results/models" / str(args.topics)
    for axis, filename, method in [
        ("region", "topic-region.tsv", "otsu"),
        ("cell", "cell-topic.tsv", "li"),
    ]:
        weights = location / filename
        common = {
            "matrix": weights,
            "target": axis,
            "method": method,
            "nbins": 100,
            "ntop": 3000 if axis == "region" else 2000,
            "smooth": "true",
        }
        execute("binarize", common, args.out / (axis + "-native"))
        execute(
            "binarize-upstream",
            {**common, "python": args.python.absolute()},
            args.out / (axis + "-upstream"),
        )


def table(path, keys):
    return (
        pd.read_csv(path, sep="\t", float_precision="round_trip")
        .set_index(keys)
        .sort_index()
    )


def numeric(a, b):
    if not a.index.equals(b.index) or not a.columns.equals(b.columns):
        raise ValueError("Numeric output dimensions or labels differ")
    av = a.to_numpy(dtype=float)
    bv = b.to_numpy(dtype=float)
    missing = np.isnan(av) != np.isnan(bv)
    finite = np.isfinite(av) & np.isfinite(bv)
    delta = np.abs(av[finite] - bv[finite])
    maximum = float(delta.max()) if delta.size else 0.0
    return {
        "values": int(av.size),
        "finite_pairs": int(finite.sum()),
        "maximum_absolute_error": maximum,
        "exact_values": int(np.count_nonzero(av == bv)),
        "mismatched_missing": int(missing.sum()),
        "pass": bool(
            not missing.any()
            and np.allclose(av, bv, rtol=0, atol=1e-11, equal_nan=True)
        ),
    }


def compare(args):
    location = args.run / "fit/results/models" / str(args.topics)
    receipt = {
        "schema_version": 1,
        "reference": "Direct pycisTopic 2.0a0 + MALLET 2.0.8, single worker",
        "topics": args.topics,
        "iterations": 150,
        "seed": 555,
        "jar_sha256": sha(args.jar),
        "input_sha256": {
            name: sha(getattr(args, name)) for name in ("regions", "cells", "matrix")
        },
        "study_driver_sha256": sha(Path(__file__)),
        "axes": {},
    }
    metrics = pd.read_csv(
        args.run / "fit/results/metrics.tsv", sep="\t", float_precision="round_trip"
    ).drop(columns="topics")
    expected = pd.read_csv(
        args.direct / "metrics.tsv", sep="\t", index_col=0, float_precision="round_trip"
    )
    expected = expected.loc[["Metric"], metrics.columns].reset_index(drop=True)
    receipt["metrics"] = numeric(expected, metrics)
    ok = receipt["metrics"]["pass"]
    for axis, filename in [("region", "topic-region.tsv"), ("cell", "cell-topic.tsv")]:
        weights = pd.read_csv(
            location / filename, sep="\t", index_col=0, float_precision="round_trip"
        )
        ref = pd.read_csv(
            args.direct / (axis + "-weights.tsv"),
            sep="\t",
            index_col=0,
            float_precision="round_trip",
        )
        results = {
            "features": len(weights),
            "weights": numeric(ref, weights),
            "binarization": {},
        }
        ok = ok and results["weights"]["pass"]
        refmem = table(args.direct / (axis + "-members.tsv"), ["topic", "feature"])
        for engine in ["native", "upstream"]:
            actual = table(
                args.run / (axis + "-" + engine) / "results/members.tsv",
                ["topic", "feature"],
            )
            common = actual.index.intersection(refmem.index)
            missing = len(refmem.index.difference(actual.index))
            extra = len(actual.index.difference(refmem.index))
            scores = numeric(refmem.loc[common], actual.loc[common])
            results["binarization"][engine] = {
                "members": len(actual),
                "expected_members": len(refmem),
                "missing": missing,
                "extra": extra,
                "scores": scores,
                "by_topic": actual.groupby(level=0).size().to_dict(),
            }
            ok = ok and not missing and not extra and scores["pass"]
        receipt["axes"][axis] = results
    receipt["status"] = "PASS" if ok else "DISCREPANCY"
    args.output.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    if not ok:
        raise ValueError("See retained study discrepancy receipt")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    subs = p.add_subparsers(dest="action", required=True)
    for mode, paths in [
        ("original", ("out", "mallet")),
        ("run", ("out", "jar", "python", "mallet")),
        ("compare", ("direct", "run", "jar", "output")),
    ]:
        sub = subs.add_parser(mode)
        for name in ("regions", "cells", "matrix", *paths):
            sub.add_argument("--" + name, required=True, type=Path)
        sub.add_argument("--topics", type=int, required=True)
        if mode == "run":
            sub.add_argument("--java", default="java")
    args = p.parse_args()
    {"original": original, "run": run, "compare": compare}[args.action](args)
