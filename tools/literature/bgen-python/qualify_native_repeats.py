"""Check native repeat-table encoding against measured scores and the original DeepRVAT BGENs."""
import argparse
import csv
import hashlib
import importlib.util
import json
import subprocess
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def main(args):
    spec = importlib.util.spec_from_file_location("study_validate", args.validator)
    validator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(validator)
    args.out.mkdir()
    genes = table(args.measured / "genes.tsv")[1:]
    keys = [g[0] for g in genes]
    labels = [("pseudovariant_gene_" + g[1], g[2], int(g[4]) - int(g[3])) for g in genes]
    panels = {}
    input_hashes = {}
    for case in ("beta25", "unweighted", "average"):
        path = args.measured / ("scores-" + case + ".tsv")
        rows = table(path)
        assert rows[0] == ["sample_id", *keys]
        ids = [r[0] for r in rows[1:]]
        if panels:
            assert ids == sample_ids
        sample_ids = ids
        panels[case] = np.array([r[1:] for r in rows[1:]], dtype=np.float64)
        input_hashes[path.name] = sha(path)
    assert len(sample_ids) == 3202 and len(keys) == 8 and len(set(sample_ids)) == len(sample_ids)
    a, b = panels["beta25"].astype(np.float32), panels["unweighted"].astype(np.float32)
    long_file = args.out / "burdens.tsv"
    with long_file.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample_id", "gene_id", "repeat_0", "repeat_1", "mean"))
        for i, sample in enumerate(sample_ids):
            for j, gene in enumerate(keys):
                writer.writerow((sample, gene, str(a[i,j]), str(b[i,j]), str((a[i,j] + b[i,j]) / np.float32(2))))
    cases = {}
    exp32 = {"beta25": a.astype(np.float64), "unweighted": b.astype(np.float64),
             "average": (a.astype(np.float64) + b.astype(np.float64)) / 2}
    options = {"beta25": ["--repeat", "0"], "unweighted": [], "average": ["--average-repeats", "true"]}
    for case, extra in options.items():
        out = args.out / case
        subprocess.run([args.java, "-jar", str(args.jar), "bgen-writer", "impairment", "--burdens",
            str(long_file), "--genes", str(args.measured / "genes.tsv"), *extra, "--out", str(out)], check=True)
        bgen = out / "data.bgen"
        source = args.original / case / "data.bgen"
        def decode(path):
            matrix, compression = validator.decode(path.read_bytes(), labels, sample_ids)
            assert compression == 2
            return matrix.astype(np.int64)
        native, original = decode(bgen), decode(source)
        expected = np.floor(exp32[case]*65535 + .5).astype(np.int64)
        assert np.array_equal(native, expected)
        delta = np.abs(native-original)
        assert delta.max() <= 1
        assert [row.split() for row in (out/"data.sample").read_text().splitlines()] == [
            ["ID_1", "ID_2"], ["0","0"], *[[k,k] for k in sample_ids]]
        cases[case] = {"native_bgen_sha256": sha(bgen), "source_bgen_sha256": sha(source),
            "options": extra, "genotype_triplets": native.size, "exact_float32_grid": True,
            "matching_original_float64_cells": int(np.sum(delta==0)),
            "differing_original_float64_cells": int(np.sum(delta!=0)),
            "max_grid_unit_difference": int(delta.max()),
            "max_abs_score_roundtrip_error": float(np.abs(native/65535 - exp32[case]).max())}
    report = {"status": "PASS", "jar_sha256": sha(args.jar), "driver_sha256_lf":
        hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
        "decoder_sha256":sha(args.validator), "measured_input_sha256": input_hashes,
        "gene_metadata_sha256": sha(args.measured/"genes.tsv"), "long_input_sha256": sha(long_file),
        "samples": len(sample_ids), "genes": len(genes), "comparison":
        "Measured human 1000 Genomes summary controls from two rare-allele-count definitions. The project long table stores float32 repeats; the original study control used float64 Zarr. Theoretical grids and differences from the direct July source are retained separately.",
        "cases": cases}
    (args.out/"NATIVE-REPEATS.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({"cases": len(cases), "cells": sum(c["genotype_triplets"] for c in cases.values()),
        "float64_disagreements": [c["differing_original_float64_cells"] for c in cases.values()]}))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "validator", "measured", "original", "out"):
        p.add_argument("--"+option, type=Path, required=True)
    p.add_argument("--java", default="java")
    main(p.parse_args())
