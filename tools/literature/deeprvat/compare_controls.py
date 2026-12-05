"""Compare full private original and packaged demonstration arrays and emit aggregate software evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import zipfile

import numpy as np


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def comparison(direct, packaged):
    run = json.loads((packaged / "run.json").read_text())
    for f, digest in run["outputs_sha256"].items():
        if sha(packaged / f) != digest:
            raise ValueError("Output digest mismatch: " + f)
    result = {}
    for fname in ("burdens.npy", "mean-burden.npy"):
        a, b = [np.load(d / fname, mmap_mode="r", allow_pickle=False) for d in (direct, packaged)]
        if a.shape != b.shape or a.dtype != np.float32 or b.dtype != np.float32:
            raise ValueError("Original or packaged shape or dtype mismatch.")
        result[fname] = {"shape": list(a.shape), "values": a.size,
                         "bitwise_differences": int(np.count_nonzero(a.view("uint32") != b.view("uint32"))),
                         "original_nonfinite": int(np.count_nonzero(~np.isfinite(a))),
                         "packaged_nonfinite": int(np.count_nonzero(~np.isfinite(b)))}
        if result[fname]["bitwise_differences"]:
            raise ValueError("A real original comparison disagreed: " + repr(result))
    for f in ("samples.tsv", "genes.tsv"):
        if (packaged / f).read_bytes() != (direct / f).read_bytes():
            raise ValueError("Original or packaged axis differs for " + f)
    result["sample_and_gene_axes_identical"] = True
    if (packaged / "repeats.tsv").read_text().splitlines()[1:] != ["repeat_%d" % i for i in range(30)]:
        raise ValueError("Unexpected checkpoint axis.")
    result.update(grouping=run["grouping"], chunks=run["chunks"], batch_size=run["batch_size"],
                  status=run["status"], warnings=run["warnings"])
    return result


def contrast(grouped, individual):
    observed = {}
    for f in ("burdens.npy", "mean-burden.npy"):
        a, b = [np.load(x / f, mmap_mode="r") for x in (grouped, individual)]
        diff = a != b
        observed[f] = {"different_values": int(diff.sum()), "max_absolute_difference": float(np.max(np.abs(a - b)))}
        if a.ndim == 3:
            observed[f]["affected_repeat_indices"] = list(map(int, np.flatnonzero(diff.any(axis=(0, 1)))))
    return observed


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--packaged-work", type=Path, help="Separate directory for packaged outputs from a new JAR revision.")
    p.add_argument("--jar", type=Path, help="Exact packaged JAR. Defaults to qualified.jar under --work.")
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    r = args.work
    saved = args.packaged_work or r
    jar = args.jar or r / "qualified.jar"
    if sha(jar) != args.jar_sha256:
        raise ValueError("Wrong qualifying JAR.")
    with zipfile.ZipFile(jar) as z:
        bridge = hashlib.sha256(z.read("org/jlinalg/omics/deeprvat/score.py")).hexdigest()
    scores = {}
    cases = ["full", "small-source", "small-individual"]
    if (saved / "packaged-full-individual").exists():
        cases.append("full-individual")
    for case in cases:
        scores[case] = comparison(r / ("direct-" + case), saved / ("packaged-" + case) / "results")
    grouped = saved / "packaged-small-source" / "results"
    individual = saved / "packaged-small-individual" / "results"
    cross = contrast(grouped, individual)
    prepared = saved / "packaged-prepare" / "results"
    prep = json.loads((prepared / "run.json").read_text())
    hashes = prep["native_input_sha256"]
    if hashes != json.loads((grouped / "run.json").read_text())["native_input_sha256"] or prep["outputs_sha256"]:
        raise ValueError("Preparation-only export disagrees with original score-mode tensors.")
    for name, expected in hashes.items():
        if sha(prepared / "native-inputs" / name) != expected:
            raise ValueError("Prepared tensor/axis/manifest changed.")
    sample_shapes = [x["shape"] for x in json.loads((prepared / "native-inputs/manifest.json").read_text())["batches"]]
    doc = {"jar_sha256": args.jar_sha256, "bridge_sha256": bridge, "release": "v1.0.0",
           "commit": "f0a2e2535e32128b67c97b48b48082e6f344a173", "original_model_doi": "10.5281/zenodo.12772611",
           "control_data_doi": "10.5281/zenodo.12742874",
           "control_scope": "The original authors' randomly generated software example. Original HDF5 "
               "genotypes and released Parquet inputs were used. No restricted human cohort was analyzed by these controls.",
           "independent_control": "Original DenseGTDataset, load_models, compute_burdens_ and the average_burdens "
               "Click callback produced Zarr scores with the authors' actual example phenotype table.",
           "comparisons": scores, "grouping_contrast_on_same_32_samples": cross,
           "prepare_only": {"matches_score_export_for_every_byte": True, "hashed_files": len(hashes),
                            "model_forward_calls": 0, "batch_shapes": sample_shapes},
           "source_grouping": "Both July Zenodo and September Git source match checkpoint paths by substring. "
               "The published Snakemake workflow passes all checkpoints jointly in ascending numeric order, so repeats "
               "1 and 2 each average 11 oriented checkpoint outputs and other repeats use one. The published "
               "models and reverse flags match Git v1.0.0 exactly."}
    if "full-individual" in scores:
        doc["grouping_contrast_on_same_1000_samples"] = contrast(
            saved / "packaged-full/results", saved / "packaged-full-individual/results")
    args.out.write_text(json.dumps(doc, indent=2) + "\n")


if __name__ == "__main__":
    main()
