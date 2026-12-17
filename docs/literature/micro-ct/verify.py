# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged micro-CT measurements to SciPy, synthetic geometry and PoreSpy."""
import argparse
import ast
from collections import Counter
import csv
import hashlib
import inspect
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
import numpy.typing as npt
import scipy
from scipy import ndimage, stats


COMMIT = "f07cc80dd57355080866bb3489896a3e05626ddc"
SHA = "6847d430f2e2528ffcd8261318d52bc0eb1885c20a6934987e809c3cb9e71dc0"


def check(valid, reason):
    if not valid:
        raise ValueError(reason)


def porespy(source):
    data = (source / "_lt_methods.py").read_bytes()
    check(hashlib.sha256(data).hexdigest() == SHA, "Restore the pinned PoreSpy _lt_methods.py")
    tree = ast.parse(data)
    methods = {"_parse_integer_radii", "_make_lt_result", "local_thickness_dt"}
    tree.body = [f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name in methods]
    env = dict(np=np, npt=npt, inspect=inspect, edt=ndimage.distance_transform_edt,
               settings=SimpleNamespace(tqdm={}), tqdm=lambda it, **kwargs: it)
    exec(compile(tree, "_lt_methods.py", "exec"), env)
    return env["local_thickness_dt"]


def table(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def reference(mask, radii, upstream):
    # Opposite-phase exterior. Integer mode runs the original PoreSpy erosion/dilation loop.
    obj = np.pad(mask, 1)
    dt = ndimage.distance_transform_edt(obj)
    if radii == "integer":
        best = upstream(obj, dt=dt, sizes=None, smooth=True)
        return np.rint(best[obj] ** 2).astype(int)
    # Independent all-radii computation using one Euclidean opening per distinct squared radius.
    distances = np.rint(dt ** 2).astype(int)
    best = np.zeros_like(distances)
    for d in sorted(np.unique(distances[obj])):
        centers = distances >= d
        covered = np.rint(ndimage.distance_transform_edt(~centers) ** 2) < d
        best[covered] = d
    check(np.array_equal(best > 0, obj), "reference coverage")
    return best[obj]


def validate(args, root):
    upstream = porespy(args.source)
    validated = []
    labels_path = root / "labels.u8"
    values_path = root / "values.f32"

    def launch(name, mode, *opts, expected=0):
        out = root / name
        result = subprocess.run([args.java, "-jar", args.jar, "micro-ct", mode, "--input",
                                 labels_path if mode != "compare" else root / "cortex/objects.tsv",
                                 "--out", out, *opts, "--no-config", "--no-log"], cwd=root,
                                capture_output=True, text=True, timeout=90)
        check(result.returncode == expected, result.stdout + result.stderr)
        check(json.loads((out / "analysis-status.json").read_text())["exit_code"] == expected, name)
        if expected:
            marker = {2: "FAIL2", 3: "SKIP3"}[expected]
            check(marker in result.stderr and marker in (out / "WARNINGS.md").read_text(), name)
            check(not any(out.glob("*.tsv")), name + " partial result")
        return out

    def run(name, mode, mask, pitch, radii, threshold=False):
        calibrated = np.where(mask == 1, 731.25, -19.5).astype("<f4")
        options = []
        data = mask.copy()
        if threshold:
            options = ["--threshold", "400"]
            calibrated.flat[np.flatnonzero(mask == 1)[0]] = 400
            data[mask == 2] = 1
        data.astype(np.uint8).tofile(labels_path)
        calibrated.tofile(values_path)
        out = launch(name, mode, "--dims", ",".join(map(str, mask.shape[::-1])), "--voxel-um", str(pitch),
                     "--density", values_path, "--radii", radii, *options)
        metrics = {r["metric"]: float(r["value"]) for r in table(out / "metrics.tsv")}
        bins = table(out / "diameters.tsv")
        expected_hist = {}
        tissue = (mask != 0) & (mask != 3)
        bone = mask == 1
        density = calibrated.astype(float)
        fraction = bone.sum() / tissue.sum()
        site = "Ct" if mode == "cortical" else "Tb"
        expected = {"TV": pitch**3 * tissue.sum(), "BV": pitch**3 * bone.sum(), "BV/TV": fraction,
                    site + ".BMD": density[tissue].mean(), site + ".TMD": density[bone].mean()}
        for metric, target in [(site + ".Th", 1), ("canal_diameter", 4) if site == "Ct" else ("Tb.Sp", 2)]:
            values = reference(mask == target, radii, upstream)
            expected[metric] = np.mean(2 * pitch * np.sqrt(values))
            expected_hist.update({(metric, int(k)): v for k, v in Counter(values).items()})
        observed = {(r["metric"], int(r["radius_squared_voxels"])): int(r["voxels"]) for r in bins}
        check(observed == expected_hist and len(bins) == len(observed), name + " diameter histogram")
        for record in bins:
            np.testing.assert_allclose(float(record["diameter_um"]),
                                       2 * pitch * np.sqrt(int(record["radius_squared_voxels"])), rtol=1e-13)
        if site == "Ct":
            expected["Ct.Po"] = 1 - fraction
            marrow = (mask == 3).sum(axis=(1, 2))
            expected["endosteal_equivalent_diameter"] = (2 * pitch * np.sqrt(marrow[marrow > 0] / np.pi)).mean()
            objects = table(out / "objects.tsv")
            for code, label, count in [(4, "canal", "canals"), (5, "lacuna", "lacunae")]:
                clusters, expected[count] = ndimage.label(mask == code, structure=np.ones((3, 3, 3)))
                expected_sizes = np.bincount(clusters.ravel())[1:] * pitch ** 3
                volumes = [float(r["volume_um3"]) for r in objects if r["type"] == label]
                np.testing.assert_allclose(sorted(volumes), sorted(expected_sizes), rtol=1e-13)
        else:
            expected["Tb.N_plate"] = fraction * 1000 / expected["Tb.Th"]
        check(metrics.keys() == expected.keys(), name + " metric keys")
        for key in expected:
            np.testing.assert_allclose(metrics[key], expected[key], rtol=1e-12, atol=1e-13, err_msg=name + " " + key)
        validated.append(dict(case=name, radii=radii, bins=len(bins), metrics=len(metrics)))
        return out

    launch("missing", "cortical", expected=3)
    zz, yy, xx = np.indices((13, 25, 27))
    radius = (xx - 13)**2 + (yy - 12)**2
    cortex = np.where(radius <= 25, 3, np.where(radius <= 144, 1, 0)).astype(np.uint8)
    cortex[:, 12, 4:7] = 4
    cortex[3:10, 12:15, 20:23] = 4
    cortex[2:5, 3:6, 11:14] = 4
    cortex[1, 19, 13] = 5
    cortex[2, 20, 14] = 5
    cortex[5, 5, 13] = 5
    cortex[9:12, 17, 18] = 5
    first = run("cortex", "cortical", cortex, 1, "euclidean")
    run("cortex-integer", "cortical", cortex, 10, "integer")
    second = cortex.copy()
    second[4:9, 12, 4:7] = 2
    second[4:6, 5, 13] = 5
    second[6, 18, 11:14] = 5
    other = run("alternate", "cortical", second, 1, "euclidean", threshold=True)
    slabs = np.where((xx % 8) < 4, 1, 2).astype(np.uint8)
    run("plates", "trabecular", slabs, 5, "integer")
    rng = np.random.default_rng(1601)
    irregular = np.where(ndimage.gaussian_filter(rng.normal(size=xx.shape), 1.35) >= .025, 1, 2)
    irregular[radius > 121] = 0
    run("irregular", "trabecular", irregular, 5, "euclidean", threshold=True)
    run("irregular-integer", "trabecular", irregular, 5, "integer")
    launch("bad-size", "trabecular", "--dims", "1,1,1", "--voxel-um", "5", expected=2)
    stats_checked = {}
    for label in ("canal", "lacuna"):
        summary = launch("ks-" + label, "compare", "--other", other / "objects.tsv", "--type", label)
        row = table(summary / "comparison.tsv")[0]
        values = [[float(r["volume_um3"]) for r in table(p / "objects.tsv") if r["type"] == label]
                  for p in (first, other)]
        d = stats.ks_2samp(*values).statistic
        np.testing.assert_allclose(float(row["ks_d"]), d, atol=1e-14)
        check(float(row["p_permutation"]) == (int(row["extreme"]) + 1) / 10000, "permutation accounting")
        stats_checked[label] = float(row["ks_d"])
    return dict(cases=validated, ks_d=stats_checked, missing_input=3, inconsistent_shape=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    args.java = args.java.absolute()
    args.jar = args.jar.absolute()
    check(not args.out.exists(), "Select a new report path")
    with TemporaryDirectory(dir=args.source.absolute()) as work:
        report = validate(args, Path(work))
    with args.jar.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    report.update(command="micro-ct", jar_sha256=digest, status="PASS", source_commit=COMMIT,
                  source_sha256=SHA, numpy=np.__version__, scipy=scipy.__version__)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
