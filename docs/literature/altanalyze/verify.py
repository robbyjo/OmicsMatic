"""Compare both native AltAnalyze operations to pinned public code on numeric fixtures."""
import argparse
import csv
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from textwrap import dedent
import warnings

import numpy as np
import scipy
from scipy import stats, linalg
import pandas as pd
import anndata as ad

if not __debug__:
    raise SystemExit("Run without -O so every check is active.")
parser = argparse.ArgumentParser(description=__doc__)
for flag in ("java", "jar", "work", "receipt", "marker", "clustering", "projection"):
    parser.add_argument("--" + flag, type=Path, required=True)
args = parser.parse_args()
root = args.work.resolve()
root.mkdir(parents=True)
assert not args.receipt.exists()


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


hashes = {k: sha(getattr(args, k)) for k in ["marker", "clustering", "projection"]}
assert hashes == {
    "marker": "db47303605d1a46fbd3311abf37576807600dbe70a8b763c22581c4a105bf9cb",
    "clustering": "317d51e24d352a48ae5bd1e30879ff103bdbe1f1a12d776d84749c35dc0d229e",
    "projection": "75fa8b71617f5f89d254191d827c92bf00a28dc206c2a8c96101b7d154638b9b",
}


def part(path, start, end):
    return dedent("\n".join(path.read_bytes().decode("latin1").splitlines()[start-1:end])) + "\n"


def read(directory, filename):
    with (directory / filename).open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(filename, rows):
    path = root / filename
    with path.open("x", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)
    return path


def run(name, op, *params, code=0):
    dest = root / name
    proc = subprocess.run([args.java, "-jar", args.jar, "altanalyze", op, *params,
                           "--out", dest, "--no-log", "--no-config"],
                          cwd=root, timeout=100, capture_output=True, text=True)
    assert proc.returncode == code, (name, proc.stderr)
    assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code
    if code:
        assert ("SKIP3" if code == 3 else "FAIL2") in proc.stderr
        assert (dest / "WARNINGS.md").is_file() and not list(dest.glob("*.tsv"))
    return dest


def markers():
    # Run the original Python 2 numeric blocks after adapting one diagnostic print.
    rng = np.random.default_rng(218)
    samples = ["s%d" % i for i in range(24)]
    indices = {"A": list(range(0, 24, 2)), "B": list(range(1, 24, 2))}
    env = dict(stats=stats, warnings=warnings, correlationDirection=1, correlateAllGenes=True,
               tissue_scores={}, genesToReport=60, compare_clusters="no", all_genes_ranked={})
    functions = part(args.marker, 130, 161).replace("print tissue, rho, uid", "print(tissue, rho, uid)")
    exec(functions + part(args.marker, 661, 671), env)
    templates = env["createReplicateCorrelationTemplate"](samples, indices)
    values = rng.normal(6, 0.82, size=(172, len(samples)))
    values[:80, ::2] += np.linspace(1.8, 4.5, 80)[:, None]
    values[80:160, 1::2] += np.linspace(2, 4.1, 80)[:, None]
    values[0] = values[79]
    names = [("g%03d" % i, "S%d" % (i if i != 0 else 79)) for i in range(len(values))]
    for uid, row in zip(names, values):
        env["PearsonCorrelationAnalysis"](uid, row, templates)
    exec(part(args.marker, 857, 888), env)
    expected = [(group, gene, symbol, r, p) for group in indices
                for gene, symbol, (r, p) in env["interim_correlations"][group]]
    assert len(expected) == 120
    expr = write("log2.tsv", [["gene", "symbol", *samples]] +
                 [[*name, *row] for name, row in zip(names, values)])
    labels = write("groups.tsv", [["sample", "group"]] +
                   [[samples[i], group] for group in indices for i in indices[group]])
    dest = run("marker-results", "markers", "--expression", expr, "--groups", labels)
    observed = read(dest, "markers.tsv")
    assert [(r["group"], r["gene"], r["symbol"]) for r in observed] == [t[:3] for t in expected]
    errors = np.abs(np.array([[float(r[k]) for k in ("rho", "p")] for r in observed]) -
                    np.array([t[3:] for t in expected]))
    assert errors.max() < 1e-12
    subset = [i for i, (g, _) in enumerate(names) if g in {t[1] for t in expected}]
    assert [r["gene"] for r in read(dest, "selected.tsv")] == [names[i][0] for i in subset]
    # Population z-scores and original PrincipalComponentAnalysis SVD, on the selected genes.
    x = values[subset]
    x = (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, keepdims=True)
    env.update(np=np, svd=linalg.svd, matrix=x.T)
    exec(part(args.clustering, 3237, 3240), env)
    coords = np.array([float(r["coordinate"]) for r in read(dest, "pca.tsv")]).reshape(3, -1)
    ref = env["vt"][:3]
    diff = np.abs(coords * np.sign(np.sum(coords * ref, axis=1, keepdims=True)) - ref).max()
    assert diff < 1e-10
    np.testing.assert_allclose([float(r["fraction"]) for r in read(dest, "fractions.tsv")],
                               env["fracs"][:3], rtol=1e-11, atol=1e-13)
    run("absent", "markers", "--expression", root / "absent.tsv", "--groups", labels, code=3)
    return dict(input_genes=len(values), selected=len(expected), samples=len(samples),
                max_absolute_error=errors.max().item(), pcs=3, max_pc_error=diff.item())


def projections():
    spec = importlib.util.spec_from_file_location("public_projection", args.projection)
    provider = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = provider
    spec.loader.exec_module(provider)
    ref = [(f"r{i}", "B", float(i), float(i % 2)) for i in range(6)]
    ref += [("outlier", "B", 1000., 4.), ("x", "A", -2., 2.), ("y", "A", 1., 3.),
            ("only", "C", 5., 5.)]
    cells = [(f"q{i}", "B" if i % 2 == 0 else "C" if i <= 11 else "A") for i in range(38)]
    ref_file = write("reference.tsv", [["cell", "group", "x", "y"], *ref])
    query_file = write("query.tsv", [["cell", "group"], *cells])

    def data(rows):
        obs = pd.DataFrame({"group": [r[1] for r in rows]}, index=[r[0] for r in rows])
        return ad.AnnData(X=np.zeros((len(rows), 1)), obs=obs)

    atlas = data(ref)
    atlas.obsm["X_umap"] = np.array([r[2:] for r in ref], dtype=np.float32)
    compared = 0
    for seed, jitter in [(42, .05), (0, 0), (2147483647, 1.5)]:
        result = provider.approximate_umap(data(cells), atlas, query_cluster_key="group",
                                           random_state=seed, jitter=jitter)
        for profile in ["study", "altanalyze3"]:
            dest = run(profile + str(seed), "project", "--reference", ref_file, "--query", query_file,
                       "--seed", str(seed), "--jitter", str(jitter), "--profile", profile)
            assert "WARNING" in (dest / "WARNINGS.md").read_text()
            observed = read(dest, "projection.tsv")
            assert [(r["cell"], r["group"]) for r in observed] == cells
            xy = np.array([[r["x"], r["y"]] for r in observed], dtype=np.float32)
            if profile == "altanalyze3":
                for r in observed:
                    ids = list(filter(bool, (r["reference_1"], r["reference_2"])))
                    assert ids == result.reference_choices[r["cell"]], (r, result.reference_choices[r["cell"]])
                np.testing.assert_array_equal(xy, result.coordinates.to_numpy())
            else:
                rng = np.random.default_rng(seed)
                for group in ["B", "A", "C"]:
                    group_rows = [i for i, r in enumerate(cells) if r[1] == group]
                    pool = [r for r in ref if r[1] == group]
                    ix = rng.integers(0, len(pool), size=len(group_rows))
                    base = np.array([pool[j][2:] for j in ix], dtype=np.float32)
                    if jitter:
                        base += rng.uniform(-jitter, jitter, size=base.shape).astype(np.float32)
                    np.testing.assert_array_equal(xy[group_rows], base)
                    for i, j in zip(group_rows, ix):
                        assert observed[i]["reference_1"] == pool[j][0] and not observed[i]["reference_2"]
            compared += len(observed)
    bad = write("bad.tsv", [["cell", "group"], ["q", "missing"]])
    run("unmatched", "project", "--reference", ref_file, "--query", bad,
        "--profile", "study", "--seed", "42", code=2)
    return dict(cells=len(cells), reference=len(ref), compared=compared, seeds=3,
                successor_exact_float32=True, study_rule_exact_float32=True,
                original_study_script="syn53237568 v1 unavailable, original draws unverified")


receipt = dict(jar_sha256=sha(args.jar), source_sha256=hashes, numpy=np.__version__, scipy=scipy.__version__,
               pandas=pd.__version__, markers=markers(), projections=projections(), exits=[0, 2, 3])
with args.receipt.open("x", encoding="utf8") as f:
    json.dump(receipt, f, indent=2)
    f.write("\n")
print(receipt)
