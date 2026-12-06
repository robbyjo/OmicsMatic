"""Build a seven-method numerical control and compare outputs from the original v2023 package.

All CTL labels, statistics and reference memberships are generated. They describe
no people or genes and do not contain COSMIC data. Run with the locked Linux
Python environment from ORIGINAL.md. Summaries are suitable for publication.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import pickle
import subprocess
from pathlib import Path

METHODS = {
    "oncodriveclustl": ("SYMBOL", "P_ANALYTICAL", "Q_ANALYTICAL"),
    "dndscv": ("gene_name", "pallsubs_cv", "qallsubs_cv"),
    "oncodrivefml": ("SYMBOL", "P_VALUE", "Q_VALUE"),
    "hotmaps": ("GENE", "Min p-value", "q-value"),
    "smregions": ("HUGO_SYMBOL", "P_VALUE", "Q_VALUE"),
    "cbase": ("gene", "p_pos", "q_pos"),
    "mutpanning": ("Name", "Significance", "FDR"),
}
# The Nextflow process supplies the Click arguments in this exact order.
# The independent config order above controls the output p/q column order.
WORKFLOW_ORDER = ("oncodrivefml", "oncodriveclustl", "dndscv", "smregions", "cbase", "mutpanning", "hotmaps")
EXTRA = {
    "oncodriveclustl": ["ENSID"],
    "dndscv": ["wmis_cv", "wnon_cv", "wspl_cv", "n_mis", "n_non"],
    "oncodrivefml": ["GENE_ID", "SAMPLES", "MUTS", "MUTS_RECURRENCE"],
}
SUFFIXES = ["step1", "step1b", "step2", "step3", "step3b", "stouffer.out.gz", "01.out.gz", "05.out.gz"]


def make(root):
    root.mkdir(parents=True, exist_ok=False)
    for name in ("cgc", "others", "regions"):
        (root / "datasets" / name).mkdir(parents=True)
    (root / "datasets/cgc/cancer_gene_census_parsed.tsv").write_text(
        "Gene Symbol\tcancer_type\n" + "".join(f"CTL{i:03}\tCONTROL\n" for i in range(1, 16)))
    (root / "datasets/others/negative_gene_set.tsv").write_text("CONTROL\tCTL092,CTL093\n")
    with gzip.open(root / "datasets/regions/cds.regions.gz", "wt") as out:
        out.write("CHROMOSOME\tSTART\tEND\tELEMENT\tSYMBOL\tSTRAND\n")
    for j, (name, fields) in enumerate(METHODS.items()):
        with gzip.open(root / f"{name}.tsv.gz", "wt") as stream:
            out = csv.writer(stream, delimiter="\t", lineterminator="\n")
            out.writerow(list(fields) + EXTRA.get(name, []))
            for i in range(1, 101):
                # Three methods give lower ranks to every artificial positive control.
                # The upstream QC, optimizer and zero-weight behavior are exercised.
                rank = 1 + ((i - 1 + (52 if j >= 4 else j)) % 100)
                p = (rank / 103.0) ** (3.4 + 0.19 * j)
                q = min(0.999, 2.0 * p)
                if name == "oncodrivefml" and i in (42, 96):
                    q = ""
                symbol = f"CTL{i:03}"
                extra = {"oncodriveclustl": [f"ID{i}"],
                         "dndscv": [1 + i/35, 0.3 + i/20, 0.4 + i/80, 3 + i % 6, i % 4],
                         "oncodrivefml": [f"ID{i}", 1 + i % 5, 3 + i % 8, i % 3]}.get(name, [])
                out.writerow([symbol, p, q] + extra)
    return root


def run(root, binary, mode, out):
    out.mkdir(parents=True, exist_ok=False)
    method_args = [a for name in WORKFLOW_ORDER for a in ("--" + name, str(root / f"{name}.tsv.gz"))]
    env = dict(os.environ, INTOGEN_DATASETS=str(root / "datasets"), OPENBLAS_NUM_THREADS="1",
               PYTHONHASHSEED="0", OMP_NUM_THREADS="1")
    if mode == "direct":
        argv = [str(binary), "-m", "intogen_combination.main", "-o", str(out / "result"), *method_args]
    else:
        argv = ["java", "-jar", str(binary), "intogen", "combine-original", "--datasets",
                str(root / "datasets"), "--python", os.environ["INTOGEN_PYTHON"], *method_args,
                "--out", str(out / "packaged")]
    with (out / "command.log").open("w") as log:
        subprocess.run(argv, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)


def find(root, suffix):
    hits = [p for p in root.rglob("*." + suffix) if p.is_file()]
    if len(hits) != 1:
        raise ValueError(f"Expected one {suffix} under {root}, found {len(hits)}")
    return hits[0]


def compare(direct, package, jar, receipt):
    from pandas import read_csv
    import numpy as np
    rows = {}
    for suffix in SUFFIXES:
        left, right = find(direct, suffix), find(package, suffix)
        if suffix in ("step1", "step3b"):
            # Only deserialize two original-generated files in these owned local run directories.
            with gzip.open(left, "rb") as a, gzip.open(right, "rb") as b:
                x, y = pickle.load(a), pickle.load(b)
            if x != y:
                raise ValueError("original ranking mapping differs: " + suffix)
            rows[suffix] = {"top_level_keys": len(x), "mapping_equal": True}
            continue
        a, b = [read_csv(p, compression="gzip", sep="\t") for p in (left, right)]
        if list(a.columns) != list(b.columns) or a.shape != b.shape:
            raise ValueError("table shape: " + suffix)
        max_error = 0.0
        for col in a.columns:
            x, y = a[col], b[col]
            if x.dtype.kind in "iuf" and y.dtype.kind in "iuf":
                if not np.allclose(x, y, atol=1e-13, rtol=1e-12, equal_nan=True):
                    raise ValueError(f"numeric values differ: {suffix} / {col}")
                finite = np.isfinite(x) & np.isfinite(y)
                if finite.any():
                    max_error = max(max_error, float((x[finite] - y[finite]).abs().max()))
            elif not x.equals(y):
                raise ValueError(f"non-numeric values differ: {suffix} / {col}")
        rows[suffix] = {"rows": len(a), "columns": len(a.columns), "max_abs_error": max_error}
    report = {"schema_version": 1, "status": "PASS", "source_commit": "ac28bb1326985aa49103914ef3c6b8474e063d89",
              "jar_sha256": hashlib.sha256(jar.read_bytes()).hexdigest(), "artifacts": rows,
              "method_input_rows": {name: 100 for name in METHODS}, "artificial_reference_positives": 15,
              "scope": "Generated CTL identifiers and inputs exercise the unmodified seven-method combination as software."}
    receipt.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="op", required=True)
    new = sub.add_parser("fixture")
    new.add_argument("root", type=Path)
    for name in ("direct", "packaged"):
        p = sub.add_parser(name)
        for label in ("root", "binary", "out"):
            p.add_argument(label, type=Path)
    p = sub.add_parser("compare")
    for label in ("direct", "packaged", "jar", "receipt"):
        p.add_argument(label, type=Path)
    a = parser.parse_args()
    if a.op == "fixture":
        make(a.root.resolve())
    elif a.op == "compare":
        compare(a.direct, a.packaged, a.jar, a.receipt)
    else:
        run(a.root.resolve(), a.binary.absolute(), a.op, a.out.resolve())
