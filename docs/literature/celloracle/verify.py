#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged R021 scoring against the pinned release and published table."""
import argparse
import ast
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
from typing import Tuple
import warnings
import zipfile

WHEEL = "1e73eecd39ef4f49eb0958b072108d7cd504a5083e7e4b60cc657cc16ed816c1"
HERE = Path(__file__).resolve().parent
PANEL = ["CranialMes", "SutureMes1", "SutureMes2", "HHIP+PreOB", "Osteoblast", "Osteocyte"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(condition, text):
    if not condition:
        raise ValueError(text)


def original(path):
    # Include only numerical definitions from the pinned wheel.
    require(sha(path) == WHEEL, "Restore the pinned 0.12.0 wheel")
    from scipy.stats import norm
    from sklearn.neighbors import NearestNeighbors
    from sklearn.linear_model import Ridge
    from sklearn.preprocessing import PolynomialFeatures
    jobs = {
        "applications/development_module": ["calculate_inner_product", "calculate_digitized_ip", "_get_bins"],
        "applications/scatter_to_grid": ["_polynomial_regression_sklearn", "scatter_value_to_grid_value"],
        "applications/differentiation_flow": ["get_gradient", "normalize_gradient", "calculate_gradient"],
        "trajectory/modified_VelocytoLoom_class": ["calculate_grid_arrows"],
    }
    scope = dict(normal=norm, np=np, pd=pd, Ridge=Ridge, NearestNeighbors=NearestNeighbors,
                 PolynomialFeatures=PolynomialFeatures, warnings=warnings, Tuple=Tuple)
    with zipfile.ZipFile(path) as z:
        for source, names in jobs.items():
            tree = ast.parse(z.read("celloracle/" + source + ".py").decode())
            for name in names:
                node, = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == name]
                exec(compile(ast.Module(body=[node], type_ignores=[]), source, "exec"), scope)
    return SimpleNamespace(**scope)


def control(work, oracle):
    rng = np.random.default_rng(42021)
    xy = rng.normal(size=(156, 2))
    xy[72:, 0] += 1.7
    t = 0.17*xy[:, 0]**2 + 0.28*xy[:, 1] + 0.41*xy[:, 0] + rng.normal(0, 0.04, len(xy))
    limits = tuple(zip(xy.min(axis=0), xy.max(axis=0)))
    grid_blocks, summary = [], []
    with (work / "cells.tsv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("condition cell cluster x y pseudotime dx dy rx ry".split())
        for mode in ["a_KO", "a_OE", "b_KO", "b_OE"]:
            shift = rng.normal(0, 0.1, (len(xy), 2))
            rnd = rng.normal(0, 0.1, (len(xy), 2))
            for i, coords in enumerate(xy):
                w.writerow([mode, str(i), "left" if i < 72 else "right", *coords, t[i], *shift[i], *rnd[i]])
            for group, idx in (("left", slice(None, 72)), ("right", slice(72, None))):
                d = SimpleNamespace(embedding=xy[idx], delta_embedding=shift[idx],
                                    delta_embedding_random=rnd[idx], corrcoef_random=True)
                oracle.calculate_grid_arrows(d, smooth=0.8, steps=(40, 40), n_neighbors=50, n_jobs=1, xylim=limits)
                d.pseudotime_on_grid = oracle.scatter_value_to_grid_value(
                    xy, d.flow_grid, t, method="polynomial", n_poly=3)
                oracle.calculate_gradient(d)
                d.mass_filter_simulation = d.total_p_mass < 0.005
                oracle.calculate_inner_product(d)
                oracle.calculate_digitized_ip(d, n_bins=10)
                mask = ~d.mass_filter_simulation
                df = d.inner_product_df
                summary.append([mode, group, len(d.embedding), len(df), df.score.mean(), df.score_randomized.mean(), "OK"])
                grid_blocks.append(pd.DataFrame(dict(
                    condition=mode, cluster=group, grid=np.flatnonzero(mask),
                    x=d.flow_grid[mask, 0], y=d.flow_grid[mask, 1], mass=d.total_p_mass[mask],
                    pseudotime=df.pseudotime, gx=d.ref_flow[mask, 0], gy=d.ref_flow[mask, 1],
                    dx=d.flow[mask, 0], dy=d.flow[mask, 1], rx=d.flow_rndm[mask, 0], ry=d.flow_rndm[mask, 1],
                    score=df.score, random_score=df.score_randomized, bin=df.pseudotime_id)))
    return pd.concat(grid_blocks, ignore_index=True), pd.DataFrame(
        summary, columns=["condition", "cluster", "cells", "retained", "mean", "random_mean", "status"])


def compare(df, path, split_bins=False):
    result = pd.read_csv(path, sep="\t", converters={k:float for k in df if df[k].dtype.kind == "f"})
    require(result.shape == df.shape and list(result) == list(df), "Check shape or schema for " + path.name)
    errors = {}
    for key in df:
        if split_bins and key == "bin":
            continue
        if df[key].dtype.kind == "f":
            np.testing.assert_allclose(result[key], df[key], atol=2e-11, rtol=1e-10, err_msg=key)
            errors[key] = float(abs(result[key]-df[key]).max())
        else:
            require((df[key] == result[key]).all(), f"Different {key} in {path.name}")
    return dict(rows=len(df), max_abs_error=errors)


def compare_grid(df, path, oracle):
    """Separate the exact digitizer check from differences in its fitted inputs."""
    result = pd.read_csv(path, sep="\t", converters={"pseudotime": float})
    report = compare(df, path, split_bins=True)
    different = []
    for (mode, cluster), block in result.groupby(["condition", "cluster"], sort=False):
        times = block.pseudotime
        edges = oracle._get_bins(times, 10)
        emitted = np.digitize(times, edges)
        require(np.array_equal(emitted, block.bin.values), "Original digitizer disagrees on identical grid times")
        ref = df.loc[block.index]
        for i in block.index[block.bin != ref.bin]:
            require(times[i] == times.max() and ref.pseudotime[i] == ref.pseudotime.max()
                    and {int(block.bin[i]), int(ref.bin[i])} == {9, 10}, "Non-endpoint bin difference")
            different.append(dict(condition=mode, cluster=cluster, grid=int(block.grid[i]),
                                  java_bin=int(block.bin[i]), python_bin=int(ref.bin[i]),
                                  java_time=float(times[i]), python_time=float(ref.pseudotime[i])))
    report.update(digitizer_mismatches_at_identical_times=0, endpoint_differences=different,
                  matched_end_to_end_bins=int(len(df)-len(different)))
    if different:
        print(f"WARNING. {len(different)} maximum-time bins differ after independent ridge fits. "
              "Inspect endpoint_differences before using bin IDs. Cluster means use raw scores.", file=sys.stderr)
    return report




def verify(args, work):
    import sklearn
    import scipy
    sys.path.insert(0, str(HERE))
    from check_summary import verify_summary

    jar = args.jar.resolve(strict=True)
    def run(name, *opts):
        folder = work / name
        subprocess.run([args.java, "-jar", jar, "celloracle", *opts, "--out", folder, "--no-config"],
                       cwd=work, check=True)
        status = json.loads((folder / "analysis-status.json").read_text())
        require(status == {"status": "completed", "exit_code": 0}, "Check " + name)
        return folder

    pinned = json.loads((HERE / "sources.json").read_text())["files"]
    for name in ["paper.xls", "celloracle.whl"]:
        require(sha(args.inputs / name) == pinned[name]["sha256"], "Check " + name)
    full = work / "scores.tsv"
    subprocess.run([sys.executable, "-B", "-I", HERE / "extract.py", "--workbook", args.inputs / "paper.xls",
                    "--out", full], check=True)
    panel = work / "six.tsv"
    with full.open(encoding="utf-8") as f, panel.open("x", encoding="utf-8", newline="") as g:
        records = csv.DictReader(f, delimiter="\t")
        writer = csv.DictWriter(g, fieldnames=["condition", *PANEL], delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    answer = dict(jar_sha256=sha(jar), verifier_sha256=sha(Path(__file__)), wheel_sha256=WHEEL,
                  python=sys.version.split()[0], numpy=np.__version__, pandas=pd.__version__,
                  sklearn=sklearn.__version__, scipy=scipy.__version__)
    for name, table in (("workbook", full), ("panel", panel)):
        result = run(name, "summarize", "--scores", table)
        answer[name] = verify_summary(table, result)

    oracle = original(args.inputs / "celloracle.whl")
    grid, stats = control(work, oracle)
    result = run("scored", "score", "--cells", work / "cells.tsv", "--details", "true")
    answer["control_sha256"] = sha(work / "cells.tsv")
    answer["grid"] = compare_grid(grid, result / "grid.tsv", oracle)
    answer["means"] = compare(stats, result / "cluster-stats.tsv")
    matrix = stats.pivot(index="condition", columns="cluster", values="mean").loc[stats.condition.unique()]
    answer["matrix"] = compare(matrix.reset_index(), result / "scores.tsv")
    answer["status"] = "PASS_WITH_ENDPOINT_DIFFERENCES" if answer["grid"]["endpoint_differences"] else "PASS"
    return answer


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", default="java")
    for option in ("jar", "inputs", "out"):
        p.add_argument("--" + option, type=Path, required=True)
    args = p.parse_args()
    try:
        import numpy as np
        import pandas as pd
        require(not os.path.lexists(args.out), "Choose a fresh --out")
        with tempfile.TemporaryDirectory() as folder:
            report = verify(args, Path(folder))
        with args.out.open("x", encoding="utf-8") as target:
            json.dump(report, target, indent=2, allow_nan=False)
            target.write("\n")
    except (ImportError, FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. Restore the documented environment, inputs and permissions or skip. {exc}", file=sys.stderr)
        sys.exit(3)
    except subprocess.CalledProcessError as exc:
        if exc.returncode == 3:
            print("SKIP3. Restore inputs or skip the unavailable analysis.", file=sys.stderr)
            sys.exit(3)
        print("FAIL2. Review command output and use a new destination.", file=sys.stderr)
        sys.exit(2)
    except Exception as exc:
        print(f"FAIL2. Check reference and result agreement. {type(exc).__name__}: {exc}", file=sys.stderr)
        sys.exit(2)
