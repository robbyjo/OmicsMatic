"""Compare packaged Java embedding density with two real Scanpy versions and SciPy.

See docs/literature/scanpy-density.md. Run first in the 1.10.4 environment
to export that wheel's existing PBMC coordinates, then in 1.13.0.
"""
import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
import inspect
import json
from pathlib import Path
import platform
import subprocess
import tempfile
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import gaussian_kde


PROFILE = version("scanpy")
PBMC_SHA = "e71d41e737c941559b7c57c9243bdb3d2c889c2adfdf00e3422ac6b46783676f"
SOURCE = {
    "1.10.4": "6d9b96fba377a034444ea95d28386ac5d1e50ea27e63676c38d7750b89e31df3",
    "1.13.0": "3f2b7ce24c04b2f231d17a9a2b99a15b1b27c9c6af17633cacef2aa268f6bbb6",
}
ATOL = 1e-10


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def export_pbmc(path):
    original = Path(sc.__file__).parent / "datasets/10x_pbmc68k_reduced.h5ad"
    assert PROFILE == "1.10.4" and digest(original) == PBMC_SHA and not path.exists()
    a = sc.datasets.pbmc68k_reduced()
    assert a.shape == (700, 765)
    b = ad.AnnData(X=None, shape=(700, 0),
                   obs=a.obs[["bulk_labels", "phase", "louvain"]].copy(),
                   obsm={k: a.obsm[k].copy() for k in ("X_umap", "X_pca")})
    b.write_h5ad(path, compression="gzip")
    restored = ad.read_h5ad(path)
    pd.testing.assert_frame_equal(b.obs, restored.obs)
    for k in b.obsm:
        np.testing.assert_array_equal(b.obsm[k], restored.obsm[k])


def read_tsv(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixture(points, labels=None, levels=None):
    n = len(points)
    obs = pd.DataFrame(index=[f"cell-{i}" for i in range(n)])
    if labels is not None:
        obs["batch"] = pd.Categorical(labels, categories=levels)
    return ad.AnnData(X=None, shape=(n, 0), obs=obs, obsm={"X_umap": np.array(points, dtype=float)})


def compare(args, root, name, data, basis="umap", groupby=None, pair=None, key=None,
            legacy_failure=False, sensitive=False, source=None):
    path = source or (root / (name + ".h5ad"))
    if source is None:
        data.write_h5ad(path)
    a = ad.read_h5ad(path)
    destination = root / name
    cmd = [args.java, "-jar", str(args.jar), "scanpy-tools", "embedding-density",
           "--h5ad", str(path), "--profile", PROFILE, "--basis", basis, "--out",
           str(destination)]
    opts = dict(basis=basis)
    if groupby:
        opts["groupby"] = groupby
        cmd.extend(["--groupby", groupby])
    if pair:
        opts["components"] = ",".join(map(str, pair))
        cmd.extend(["--components", opts["components"]])
    if key:
        opts["key_added"] = key
        cmd.extend(["--key-added", key])
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=root, timeout=120)
    report = dict(name=name, cells=a.n_obs, options=opts, java_exit=proc.returncode)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            sc.tl.embedding_density(a, **opts)
        except (ValueError, np.linalg.LinAlgError) as exc:
            assert legacy_failure and PROFILE == "1.10.4", (name, exc)
            assert proc.returncode == 2 and "FAIL2" in proc.stderr, (name, proc)
            assert not any((destination / f).exists() for f in ("density.tsv", "groups.tsv", "params.json"))
            return dict(report, upstream_error=type(exc).__name__)
        report["density_warnings"] = sum("density is NaN" in str(x.message) for x in w)
    assert not (legacy_failure and PROFILE == "1.10.4")
    assert proc.returncode == 0, (name, proc)
    base = "draw_graph_fa" if basis == "fa" else basis
    output = key or (base + "_density" + (("_" + groupby) if groupby else ""))
    params = json.loads((destination / "params.json").read_text())
    assert params["key"] == output and params["profile"] == PROFILE
    for k in ("covariate", "components"):
        assert params[k] == a.uns[output + "_params"][k]
    rows = read_tsv(destination / "density.tsv")
    assert [r["cell"] for r in rows] == list(a.obs_names)
    raw = np.array([float(r["raw_density"]) for r in rows])
    scaled = np.array([float(r["density"]) for r in rows])
    ref = a.obs[output].to_numpy()
    groups = read_tsv(destination / "groups.tsv")
    col = a.obs[groupby] if groupby else None
    levels = list(col.cat.categories) if groupby else [""]
    assert [str(x) for x in levels] == [g["group"] for g in groups]
    obsm_key = base if PROFILE == "1.13.0" and base in a.obsm else "X_" + base
    indices = np.array(pair or [1, 2]) - int(base != "diffmap")
    assert params["embedding"] == obsm_key
    assert params["zero_based_columns"] == (indices % a.obsm[obsm_key].shape[1]).tolist()
    max_raw = 0.0
    for level, g in zip(levels, groups):
        mask = (col == level).to_numpy() if groupby else np.ones(a.n_obs, dtype=bool)
        assert int(g["cells"]) == mask.sum()
        assert all(rows[i]["status"] == g["status"] and rows[i]["group"] == str(level)
                   for i in np.flatnonzero(mask))
        if g["status"] in ("TOO_FEW", "SINGULAR"):
            assert np.isnan(raw[mask]).all() and np.isnan(ref[mask]).all()
            assert g["status"] in proc.stderr
            continue
        points = a.obsm[obsm_key][mask][:, indices].T
        kde = gaussian_kde(points)
        expected = kde(points)
        np.testing.assert_allclose(raw[mask], expected, rtol=0, atol=ATOL)
        np.testing.assert_allclose([float(g[k]) for k in ("scott_factor", "raw_min", "raw_max")],
                                   [kde.factor, expected.min(), expected.max()], rtol=0, atol=ATOL)
        max_raw = max(max_raw, float(abs(raw[mask] - expected).max()))
    if groupby and col.isna().any():
        for i in np.flatnonzero(col.isna().to_numpy()):
            assert rows[i]["status"] == "UNASSIGNED" and scaled[i] == ref[i] == 0 and np.isnan(raw[i])
        assert "UNASSIGNED" in proc.stderr
    report.update(max_abs_raw=max_raw, groups=len(groups), statuses=[g["status"] for g in groups],
                  nan_count=int(np.isnan(ref).sum()))
    if sensitive:
        assert groups[0]["status"] in ("UNSTABLE_RANGE", "CONSTANT")
        assert "NO_RESULT" in proc.stderr
        return dict(report, java_scaled=[str(float(x)) for x in scaled],
                    scanpy_scaled=[str(float(x)) for x in ref])
    np.testing.assert_allclose(scaled, ref, equal_nan=True, atol=ATOL, rtol=0)
    matched = np.isfinite(ref)
    return dict(report, max_abs_scaled=float(np.max(abs(scaled[matched] - ref[matched]), initial=0)),
                finite_scaled=int(matched.sum()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--pbmc", type=Path, required=True)
    p.add_argument("--export-pbmc", action="store_true")
    p.add_argument("--report", type=Path, required=True)
    args = p.parse_args()
    args.jar = args.jar.resolve(strict=True)
    assert not args.report.exists()
    source = Path(inspect.getsourcefile(inspect.unwrap(sc.tl.embedding_density)))
    assert digest(source) == SOURCE[PROFILE]
    if args.export_pbmc:
        export_pbmc(args.pbmc)
    results = []
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)

        def check(name, data=None, **kw):
            print(name, flush=True)
            results.append(compare(args, root, name, data, **kw))

        assert ad.read_h5ad(args.pbmc).n_obs == 700
        check("pbmc-umap", source=args.pbmc)
        check("pbmc-umap-label", source=args.pbmc, groupby="bulk_labels")
        check("pbmc-pca-cycle", source=args.pbmc, basis="pca", pair=[10, 3], groupby="phase", key="cycle")
        rng = np.random.default_rng(4811)
        a = fixture(rng.normal(size=(193, 3)), ["NA", "A", None, "B"] * 48 + ["A"],
                    ["B", "A", "NA"])
        a.obsm["X_diffmap"] = rng.normal(size=(193, 3))
        a.obsm["X_draw_graph_fa"] = rng.normal(size=(193, 2))
        a.obsm["umap"] = rng.normal(size=(193, 3))
        check("key-precedence", a, groupby="batch")
        check("diffmap", a, basis="diffmap")
        check("negative-index", a, pair=[-1, 0])
        check("fa", a, basis="fa")
        check("small-unused", fixture(rng.normal(size=(9, 2)), ["good"] * 7 + ["small"] * 2,
                                      ["good", "small", "unused"]), groupby="batch", legacy_failure=True)
        check("rank-one", fixture([[x, 2*x] for x in range(1, 6)]), legacy_failure=True)
        check("constant-axis", fixture([[x, 7.1] for x in range(1, 13)]), legacy_failure=True)
        check("too-small", fixture([[0, 1]]), legacy_failure=True)
        check("triangle", fixture([[0, 0], [1, 0], [0, 1]]), sensitive=True)
        check("square", fixture([[0, 0], [1, 0], [0, 1], [1, 1]]), sensitive=True)
    report = dict(python=platform.python_version(), versions={
        k: version(k) for k in ("scanpy", "numpy", "scipy", "pandas", "anndata", "h5py")},
        source_sha256=digest(source), source_example_sha256=PBMC_SHA, atol=ATOL, cases=results)
    with args.report.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
