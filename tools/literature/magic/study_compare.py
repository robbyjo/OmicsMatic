"""Check MAGIC on two public wild-type libraries from P062, using prespecified QC transcripts."""
import argparse
import json
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from threadpoolctl import threadpool_limits

SAMPLES = {"GSM8850985": "WT3m1", "GSM8850986": "WT3m4"}
QC = ["Actb", "Gapdh", "Ppia", "Rplp0", "Rps18", "Tbp"]
CASES = [*SAMPLES, "balanced"]


def file_hash(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def write_json(path, obj):
    with path.open("x", encoding="utf-8") as out:
        json.dump(obj, out, indent=2, allow_nan=False)
        out.write("\n")


def load_inputs(src, acc):
    prefix = acc + "_" + SAMPLES[acc] + "_"
    names = pd.read_csv(src / (prefix + "features.tsv.gz"), sep="\t", header=None, dtype=str, keep_default_na=False)
    ids = pd.read_csv(src / (prefix + "barcodes.tsv.gz"), sep="\t", header=None)[0]
    assert ids.is_unique and names[0].is_unique and set(names[2]) == {"Gene Expression"}
    counts = mmread(src / (prefix + "matrix.mtx.gz")).tocsr()
    assert counts.shape == (len(names), len(ids)) and counts.min() >= 0
    totals = np.asarray(counts.sum(axis=0)).ravel()
    assert np.all(totals > 0)
    return names, ids, counts, totals


def prepare(src, work):
    work.mkdir()
    table = []
    for acc in SAMPLES:
        names, ids, counts, totals = load_inputs(src, acc)
        detected = np.asarray(counts.getnnz(axis=1)).ravel() / len(ids)
        table.append((names, detected))
    names, first = table[0]
    assert names.equals(table[1][0])
    available = (~names[1].duplicated(keep=False)).to_numpy() & (np.minimum(first, table[1][1]) >= .05)
    common = np.flatnonzero(available)
    # Evenly spaced across the source feature order; require presence in each library.
    chosen = set(common[np.linspace(0, len(common)-1, 128, dtype=int)])
    for gene in QC:
        index, = np.flatnonzero(names[1] == gene)
        chosen.add(index)
    rows = sorted(chosen)
    (work / "genes.txt").write_text("\n".join(QC) + "\n")
    measured = {}
    balanced = []
    groups = []
    for acc in SAMPLES:
        names, ids, counts, totals = load_inputs(src, acc)
        # Library sizes are computed using all features before panel selection.
        x = np.sqrt(counts[rows].T.toarray().astype(float) * (10_000 / totals[:, None]))
        cells = acc + "_" + ids.astype(str)
        frame = pd.DataFrame(x, columns=list(names[1].iloc[rows]), index=pd.Index(cells, name="cell"))
        frame.to_csv(work / (acc + ".tsv"), sep="\t", float_format="%.17g")
        take = np.linspace(0, len(ids)-1, 512, dtype=int)
        balanced.append(frame.iloc[take])
        groups.extend([acc] * len(take))
        measured[acc] = dict(cells=len(ids), source_features=len(names), nonzero_entries=counts.nnz,
                             library_size_range=[int(totals.min()), int(totals.max())])
    panel = pd.concat(balanced)
    panel.to_csv(work / "balanced.tsv", sep="\t", float_format="%.17g")
    pd.DataFrame({"library": groups}, index=panel.index).to_csv(work / "metadata.tsv", sep="\t")
    write_json(work / "inputs.json", dict(sources=measured, graph_features=len(rows), balanced_cells=len(panel),
               output_genes=QC, preparation="Per-cell full-library counts per 10,000, square root; no cell exclusions.",
               graph_features_selection="128 evenly spaced unique symbols detected in at least 5% of each library, plus six prespecified QC genes.",
               comparison_selection="512 cells evenly spaced in barcode file order from each library."))


def read(path):
    return pd.read_csv(path, sep="\t", index_col=0, float_precision="round_trip")


def oracle(work, case):
    import magic
    x = read(work / (case + ".tsv"))
    np.random.seed(0)
    n_pca = None if case == "balanced" else 30
    op = magic.MAGIC(knn=5, decay=1, t=3, n_pca=n_pca, solver="exact", random_state=0, n_jobs=1, verbose=0)
    result = op.fit_transform(x, genes=QC)
    result.to_csv(work / (case + "-direct.tsv"), sep="\t", float_format="%.17g")
    # Validate the same output with three explicit multiplications of the fitted transition operator.
    manual = x[result.columns].to_numpy()
    for _ in range(3):
        manual = op.diff_op @ manual
    delta = float(np.max(np.abs(manual-result.to_numpy())))
    assert delta < 1e-9
    write_json(work / (case + "-oracle.json"), dict(cells=len(x), features=x.shape[1], graph_edges=int(op.diff_op.nnz),
               reported_genes=list(result.columns), direct_vs_three_multiplications_max_abs=delta))


def packaged(work, jar, case):
    verified_jar = file_hash(jar)
    def run(op, *args):
        subprocess.run(["java", "-Djava.awt.headless=true", "-Xmx6g", "-jar", str(jar), "magic", op,
                        *map(str, args)], check=True)
    opts = ["--expression", work / (case + ".tsv"), "--genes", work / "genes.txt", "--n-pca",
            "none" if case == "balanced" else "30", "--knn", "5", "--decay", "1", "--t", "3", "--seed", "0"]
    direct = read(work / (case + "-direct.tsv"))
    res = json.loads((work / (case + "-oracle.json")).read_text())
    for op in (["impute-original", "impute"] if case == "balanced" else ["impute-original"]):
        dest = work / (case + "-" + op)
        run(op, *opts, *(["--python", sys.executable] if op == "impute-original" else []), "--out", dest)
        observed = read(dest / "imputed.tsv")
        assert observed.index.equals(direct.index) and observed.columns.equals(direct.columns)
        err = np.abs(observed.to_numpy() - direct.to_numpy())
        res[op] = dict(entries=int(err.size), max_abs=float(err.max()), mean_abs=float(err.mean()))
        assert err.max() < (2e-8 if op == "impute-original" else 5e-5), res[op]
        if case == "balanced":
            violin = work / ("violin-" + op)
            run("violin", "--imputed", dest / "imputed.tsv", "--metadata", work / "metadata.tsv",
                "--gene", "Ppia", "--group", "library", "--out", violin)
            summary = pd.read_csv(violin / "summary.tsv", sep="\t", index_col="group")
            metadata = read(work / "metadata.tsv")
            distribution = read(violin / "distribution.tsv")
            assert distribution.index.equals(observed.index)
            assert np.array_equal(distribution["group"].to_numpy(), metadata["library"].to_numpy())
            assert np.max(np.abs(distribution["value"].to_numpy()-observed["Ppia"].to_numpy())) < 1e-12
            for label in SAMPLES:
                vals = observed.loc[metadata.library == label, "Ppia"]
                row = summary.loc[label]
                assert row["cells"] == len(vals) and row["zeros"] == int((vals == 0).sum())
                assert np.allclose(np.quantile(vals,[0,.25,.5,.75,1]), row[["minimum","q1","median","q3","maximum"]].astype(float), atol=1e-12, rtol=0)
            from PIL import Image
            with Image.open(violin / "violin.png") as img:
                assert img.width >= 760 and img.height == 560 and img.convert("L").getextrema()[0] < 128
            res[op]["violin"] = dict(gene="Ppia", library_groups=len(summary), checked_cell_values=len(distribution),
                                     source="Compared with NumPy linear quantiles and the labeled expression matrix.")
    assert file_hash(jar) == verified_jar
    res["jar_sha256"] = verified_jar
    write_json(work / (case + "-checks.json"), res)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prepare","oracle","packaged","summarize"])
    parser.add_argument("work", type=Path)
    parser.add_argument("--sources", type=Path)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--case", choices=CASES)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        if args.action == "prepare":
            prepare(args.sources, args.work)
        elif args.action == "oracle":
            oracle(args.work, args.case)
        elif args.action == "packaged":
            packaged(args.work, args.jar.resolve(), args.case)
        else:
            result = json.loads((args.work / "inputs.json").read_text())
            result.update(status="PASS", jar_sha256=file_hash(args.jar), paper="P062", cases={c:json.loads((args.work / (c+"-checks.json")).read_text()) for c in CASES},
                          scope="Numerical comparison on two public wild-type libraries using declared panel and normalization choices. Historical plot inputs and settings are unavailable.")
            assert all(rec["jar_sha256"] == result["jar_sha256"] for rec in result["cases"].values())
            write_json(args.work / "comparison.json", result)
