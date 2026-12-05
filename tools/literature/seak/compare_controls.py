"""Qualify all supported SEAK score-test operations against independent original reference values."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def compare(root, target, original, runner, jobs=2):
    scenarios = [(key, method) for key in original for method in ("auto", "davies", "saddle")]

    def case(chosen):
        key, method = chosen
        trait, background, condition, kernel = key.split(".")
        main = root / "fixtures" / trait
        dest = target / (key + "." + method)
        cmd = runner + ["--samples", str(main / "samples.tsv"), "--scores", str(main / "scores.tsv"),
                        "--sets", str(main / "sets.tsv"), "--trait", trait, "--covariates", "cov1,cov2",
                        "--kernel", kernel, "--method", method, "--out", str(dest)]
        if background == "kinship":
            cmd += ["--kinship", str(main / "kinship.tsv")]
        if condition != "none":
            cmd += ["--condition", str(main / "condition.tsv"), "--condition-mode", condition,
                    "--condition-sets", str(main / "condition-sets.tsv")]
        environment = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        with (target / (dest.name + ".log")).open("wb") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True, env=environment)
        results = dest / "results" if (dest / "results").is_dir() else dest
        meta = json.loads((results / "run.json").read_text())
        if meta["outputs_sha256"]["tests.tsv"] != sha(results / "tests.tsv") or meta["reported_count"] != 3:
            raise ValueError(key + ": incomplete original comparison.")
        errors = {"statistic": 0., "p_value": 0., "beta": 0., "variance": 0.}
        n = 0
        with (results / "tests.tsv").open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                ref = original[key][row["set_id"]]
                if row["status"] != "reported" or int(row["n_samples"]) != 50:
                    raise ValueError("Unexpected row status or cohort size.")
                for column, truth in (("statistic", "statistic"), ("p_value", method), ("beta", "beta"), ("variance", "variance")):
                    if truth not in ref:
                        if row[column] != "NA":
                            raise ValueError("Unexpected coefficient for " + key)
                        continue
                    expected = ref[truth]
                    got = float(row[column])
                    if not np.isclose(got, expected, rtol=3e-10, atol=2e-14):
                        raise AssertionError(str((key, method, row["set_id"], column, expected, got)))
                    errors[column] = max(errors[column], abs(got - expected))
                n += 1
        if n != 3:
            raise ValueError("A source control set is missing.")
        return key, method, n, errors

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        completed = list(pool.map(case, scenarios))
    return {"tested_scenarios": len(original), "distinct_original_model_set_combinations": 3 * len(original),
            "completed_normal_entry_invocations": len(completed), "set_results_compared": sum(row[2] for row in completed),
            "methods": ["auto", "davies", "saddle"], "tolerance": {"absolute": 2e-14, "relative": 3e-10},
            "maximum_absolute_difference": {k: max(row[3][k] for row in completed) for k in completed[0][3]},
            "scenarios": sorted(original),
            "inputs": "50 quantitative and 50 binary samples from the authors' released dummy PLINK genotypes; "
                      "original covariates and outcomes; first six complete variable SNPs for the sets, "
                      "three additional SNPs for conditioning, supplied background genotypes for a GRM."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--target", type=Path, required=True)
    p.add_argument("--python", required=True)
    p.add_argument("--jar", type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--receipt", type=Path, required=True)
    a = p.parse_args()
    a.target.mkdir(parents=True, exist_ok=False)
    if a.jar and (not a.jar_sha256 or sha(a.jar) != a.jar_sha256):
        raise SystemExit("Verify the exact source-qualified JAR checksum.")
    cmd = (["java", "-XX:ActiveProcessorCount=1", "-Xmx300m", "-jar", str(a.jar), "seak", "test", "--python", a.python]
           if a.jar else [a.python, str(a.work / "score.py")])
    summary = compare(a.work, a.target, json.loads((a.work / "original-all.json").read_text()), cmd, a.jobs)
    summary.update(jar_sha256=a.jar_sha256, bridge_sha256=sha(a.work / "score.py"),
                   original_commit="2d49c3977b22ed26587c864967726ab3bb6ba70e")
    a.receipt.write_text(json.dumps(summary, indent=2) + "\n")
