"""Check packaged P234 PCA outputs against independent default scikit-learn fits, in deposited order."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def table(path):
    with path.open(encoding="utf8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        fields = next(rows)
        ids, data = [], []
        for row in rows:
            ids.append(row[0])
            data.append([float(value) for value in row[1:]])
    return fields, ids, np.asarray(data, dtype=np.float64)


def hash_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(index, output, source):
    summary = json.loads((source / "summary.json").read_bytes())
    if (summary["sklearn"], summary["solver"], summary["status"]) != ("1.3.2", "full", "passed"):
        raise ValueError("Require completed original scikit-learn 1.3.2 full-SVD results")
    file_index = json.loads((source / "original-file-index.json").read_bytes())
    with index.open(encoding="utf8") as stream:
        entries = list(csv.DictReader(stream, delimiter="\t"))
    with (output / "runs.tsv").open(encoding="utf8") as stream:
        runs = list(csv.DictReader(stream, delimiter="\t"))
    if ([item["panel"] for item in runs] != [item["panel"] for item in entries]
            or any(int(item["exit_code"]) for item in runs)):
        raise ValueError("Missing, failed or out-of-order packaged runs")
    counters = {}
    maxima = {}
    summaries = []
    if [r["panel"] for r in file_index] != [e["panel"] for e in entries]:
        raise ValueError("Original cluster order differs from the source index")
    for entry, verified in zip(entries, file_index):
        work = output / entry["panel"]
        matrix = index.parent / entry["matrix"]
        columns, samples, values = table(matrix)
        features = columns[1:]
        if columns[0] != "sample" or values.shape != (int(entry["samples"]), int(entry["genes"])):
            raise ValueError("Unexpected matrix shape or identifiers: " + entry["panel"])
        source_dir = source / entry["panel"]
        raw_scores = source_dir / "direct-scores.tsv"
        raw_model = source_dir / "source.npz"
        if hash_file(raw_scores) != verified["score_sha256"] or hash_file(raw_model) != verified["statistics_sha256"]:
            raise ValueError("Original score/model digest changed for " + entry["panel"])
        score_header, source_samples, scores = table(raw_scores)
        pcs = ["PC" + str(k+1) for k in range(verified["axes"])]
        if score_header != ["sample", *pcs] or source_samples != samples:
            raise ValueError("Original sample or PC order differs")
        with np.load(raw_model, allow_pickle=False) as model:
            reference = {
                "scores": (["sample", *pcs], samples, scores),
                "loadings": (["feature", *pcs], features, model["components"].T),
                "means": (["feature","mean"], features, model["mean"][:, None]),
                "variance": (["component","singular_value","explained_variance","explained_variance_ratio"], pcs,
                             np.column_stack((model["singular_values"], model["explained_variance"],
                                              model["explained_variance_ratio"]))),
            }
        errors = {}
        for name, (header, ids, expected) in reference.items():
            columns_out, ids_out, observed = table(work / (name + ".tsv"))
            if (columns_out != header or ids_out != ids or observed.shape != expected.shape
                    or not np.all(np.isfinite(expected)) or not np.allclose(observed, expected, rtol=2e-9, atol=2e-10)):
                raise ValueError("Signed values or identifiers differ for " + entry["panel"] + " " + name)
            errors[name] = float(np.max(np.abs(observed - expected), initial=0))
            counters[name] = counters.get(name, 0) + observed.size
            maxima[name] = max(maxima.get(name, 0), errors[name])
        summaries.append(dict(panel=entry["panel"], features=len(features), components=len(pcs),
                              matrix_sha256=hash_file(matrix), maximum_errors=errors))
    return dict(status="PASS", reference_version=summary["sklearn"], reference_solver="PCA() default, verified full",
                source_file_index_sha256=hash_file(source / "original-file-index.json"),
                index_sha256=hash_file(index), clusters=len(summaries), principal_components=sum(r["components"] for r in summaries),
                signed_scores_and_loadings_compared_without_reorientation=True, entries=counters,
                maximum_absolute_error=maxima, panels=summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = compare(args.index, args.native, args.source)
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(json.dumps({k:v for k,v in result.items() if k != "panels"}))
