"""Compare native and original NumPy polyfit at several predictor and response scales.

Run with the chosen NumPy release's Python interpreter. The external JAR runs the
native method and then the original method in this exact interpreter.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import warnings

import numpy as np


def challenge():
    index = np.arange(1.0, 10.0)
    response = 3 * index + 4 + np.array([.1, -.02, .04, .12, -.3, .25, .01, -.18, .14])
    cases = {f"offset-{power}": (10.0 ** power + index, response) for power in (0, 4, 8, 10, 12, 14, 15, 16)}
    cases.update({f"scale-{power}": (index * 10.0 ** power, response) for power in (-155, -150, 150, 155)})
    cases.update({f"response-{power}": (index, response * 10.0 ** power) for power in (-295, -200, 150, 295)})
    return cases


def launch(jar, path, out, args, expected=0):
    command = ["java", "-jar", str(jar), "numpy", "polyfit", "--input", str(path),
               "--out", str(out), "--reference-version", np.__version__, "--no-config", "--no-log", *args]
    process = subprocess.run(command, capture_output=True, text=True)
    if process.returncode != expected:
        raise RuntimeError(f"{command}: expected {expected}, received {process.returncode}: {process.stderr[-1200:]}")
    return process.stderr


def load_fits(directory):
    with (directory / "fits.tsv").open() as source:
        return {r["series"]: r for r in csv.DictReader(source, delimiter="\t")}


def same(left, right):
    return left == right or (math.isnan(left) and math.isnan(right))


def check(jar, directory):
    directory.mkdir()
    data = challenge()
    path = directory / "points.tsv"
    with path.open("x") as output:
        output.write("series\tx\ty\n")
        for name, (x, y) in data.items():
            for a, b in zip(x, y):
                output.write(f"{name}\t{a}\t{b}\n")
    native = directory / "native"
    upstream = directory / "upstream"
    native_warning = launch(jar, path, native, [])
    launch(jar, path, upstream, ["--python", sys.executable])
    native_rows, original_rows = load_fits(native), load_fits(upstream)
    assert list(original_rows) == list(native_rows) == list(data)
    checks = []
    for name, (x, y) in data.items():
        with warnings.catch_warnings(), np.errstate(over="ignore", invalid="ignore"):
            warnings.simplefilter("ignore")
            coef, residual, rank, singular, cutoff = np.polyfit(x, y, 1, full=True)
        expected = [*coef, float(rank), *singular, cutoff]
        fields = ["slope", "intercept", "rank", "singular_1", "singular_2", "rcond"]
        stored = original_rows[name]
        assert int(stored["n"]) == len(x)
        assert all(same(float(stored[f]), float(v)) for f,v in zip(fields, expected)), name
        assert (same(float(stored["residual_ss"]), float(residual[0])) if residual.size
                else stored["residual_ss"] == ""), name
        local = native_rows[name]
        assert int(local["rank"]) == rank
        native_coef = np.array([float(local["slope"]), float(local["intercept"])])
        actual = np.polyval(native_coef, x)
        reference = np.polyval(coef, x)
        difference = float(np.max(abs(actual-reference)) / np.max(abs(y)))
        # The Java diagnostic uses its own SVD. These cases have no borderline cutoff.
        ill = bool(rank == 2 and singular[1] <= np.sqrt(np.finfo(float).eps) * singular[0])
        assert ("Ill-conditioned fit for " + name + "." in native_warning) == ill, name
        assert ("RankWarning for " + name + "." in native_warning) == (rank < 2), name
        if not ill:
            assert difference < 1e-10, (name, difference)
        checks.append(dict(series=name, rank=int(rank), ill_conditioned=ill,
                maximum_prediction_difference_relative_to_peak_response=difference,
                maximum_relative_coefficient_difference=float(max(abs(native_coef-coef)/np.maximum(abs(coef),np.finfo(float).tiny)))))
    invalid = directory / "zero.tsv"
    invalid.write_text("series\tx\ty\nfine\t2\t1\nzero\t0\t2\nzero\t0\t3\n")
    failing = directory / "failed"
    message = launch(jar, invalid, failing, ["--python", sys.executable], 2)
    assert "zero" in message and not (failing / "fits.tsv").exists()
    missing = directory / "skipped"
    launch(jar, directory / "not-found.tsv", missing, ["--python", sys.executable], 3)
    assert not (missing / "fits.tsv").exists()
    return dict(status="PASS", numpy=np.__version__, jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
                direct_and_original_worker_results_exact=len(checks), full_rank_ill_conditioning_warnings=sum(r["ill_conditioned"] for r in checks),
                native_rank_matches=len(checks), undefined_fit_exited_2=True, missing_input_exited_3=True,
                cases=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = check(args.jar.resolve(), args.out.resolve())
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
