"""Compare the shipped native command against the public gpu-coloc example on CPU."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import torch


def run(root, scratch, command, hashes):
    for name, expected in hashes.items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Restore the pinned upstream file {name}")
    sys.path.insert(0, str(root))
    from gpu_coloc.coloc import coloc_bf_bf_torch, trim

    blocks = []
    for label, table in [("eqtl", "example_eQTL_table"), ("gwas", "example_gwas_table")]:
        directory = scratch / label
        summary = scratch / f"{label}.tsv"
        subprocess.run([sys.executable, "-B", root / f"summary_and_signals_examples/{label}_signals.py",
                        "--input_table", root / f"example_data/{table}.tsv",
                        "--summary", summary, "--output", directory], check=True, cwd=root)
        # Only consume the fresh products of the two hash-checked scripts above.
        records = []
        for name in pd.read_csv(summary, sep="\t").signal:
            if Path(name).name != name:
                raise ValueError("Invalid signal name")
            row = pd.read_pickle(directory / f"{name}.pickle").iloc[0].rename(name)
            if not row.index.is_unique or not np.isfinite(row.values).all():
                raise ValueError(f"Check signal {name}")
            records.append(row)
        matrix = pd.DataFrame(records).fillna(-1e6)
        if not matrix.index.is_unique or not len(matrix):
            raise ValueError("Need uniquely named signals")
        blocks.append(matrix)
    eqtl, gwas = blocks
    keep = trim(eqtl, gwas)
    valid = {(eqtl.index[i], gwas.index[j]) for i, j in keep[["i", "j"]].itertuples(index=False, name=None)}
    original = coloc_bf_bf_torch(eqtl, gwas, p1=1e-4, p2=1e-4, p12=5e-6, device="cpu")["summary"]
    expected = {(eqtl.index[i], gwas.index[j]): (h3, h4)
                for i, j, h3, h4 in original.itertuples(index=False, name=None)}
    eq_path, gw_path = scratch / "left.tsv", scratch / "right.tsv"
    with eq_path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["signal", "variant", "lbf"])
        for signal, row in eqtl.iterrows():
            writer.writerows((signal, k, v) for k, v in row.items() if v > -100000)
    raw = pd.read_csv(root / "example_data/gwas_test.tsv", sep="\t")
    effects = {"chrX_" + str(int(r.GENPOS)) + "_" + r.ALLELE0 + "_" + r.ALLELE1:
               (r.Effect, r.StdErr) for r in raw.itertuples() if r.CHROM == 23}
    with gw_path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["signal", "variant", "beta", "se"])
        for signal, row in gwas.iterrows():
            writer.writerows((signal, k, *effects[k]) for k, v in row.items() if v > -100000)
    out = scratch / "java"
    subprocess.run([*command, "--left", eq_path, "--right", gw_path, "--right-type", "quant",
                    "--out", out], check=True)
    with (out / "pairs.tsv").open() as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    actual = {(r["signal1"], r["signal2"]): r for r in records}
    if len(records) != len(expected) or set(expected) != set(actual) or not valid:
        raise ValueError("Pair coverage differs or no retained comparisons")
    if valid != {k for k, r in actual.items() if r["status"] in ("retained", "below_h4")}:
        raise ValueError("Overlap selection differs")
    errors = []
    undefined = []
    for key in sorted(valid):
        row = actual[key]
        pp = [float(row[f"PP.H{i}"]) for i in range(5)]
        if not all(0 <= x <= 1 for x in pp) or abs(sum(pp) - 1) > 1e-12:
            raise ValueError(f"Invalid normalized posterior for {key}")
        h3, h4 = expected[key]
        if not (math.isfinite(h3) and math.isfinite(h4)):
            undefined.append(key)
            continue
        errors.append(max(abs(h3-pp[3]), abs(h4-pp[4])))
        if (h4 > 0.9) != (row["status"] == "retained"):
            raise ValueError(f"H4 decision differs for {key}")
    if not errors or max(errors) > 2e-5:
        raise ValueError(f"Insufficient agreement {errors}")
    return dict(torch=str(torch.__version__), pandas=pd.__version__, numpy=np.__version__, device="cpu",
                signal_counts=[len(eqtl), len(gwas)], block_variants=[eqtl.shape[1], gwas.shape[1]],
                pairs=len(actual), passed_overlap=len(valid), finite_comparisons=len(errors),
                undefined_upstream=undefined, max_absolute_error_h3_h4=max(errors),
                java_h4_above_0_9=sum(r["status"] == "retained" for r in records))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("jar", type=Path)
    args = parser.parse_args()
    pins = json.loads(Path(__file__).with_name("gpu-coloc.json").read_text())
    with tempfile.TemporaryDirectory() as tmp:
        report = run(args.upstream.resolve(), Path(tmp), ["java", "-jar", str(args.jar.resolve()), "gpu-coloc",
                      "--no-config", "--no-log"], pins["sha256"])
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
