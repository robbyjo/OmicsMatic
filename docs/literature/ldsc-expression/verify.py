# SPDX-License-Identifier: GPL-3.0-or-later
"""End-to-end rg-batch, complexheatmap and rg-expression comparison with independent SciPy checks."""
import argparse
import csv
import itertools
import json
import random
import runpy
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr


def run(java, jar, work, args, expected=0):
    proc = subprocess.run([java, "-jar", jar, *args], cwd=work, capture_output=True, text=True)
    if proc.returncode != expected:
        raise RuntimeError(f"{args} exited {proc.returncode}\n{proc.stderr[-1200:]}")


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pair(row):
    return tuple(sorted((row["trait1"], row["trait2"])))


def check(java, jar, folder):
    prior = runpy.run_path(str(Path(__file__).resolve().parents[1]/"ldsc-batch"/"verify.py"))
    prior["prepare"](folder, False)
    run(java, jar, folder, ["ldsc-tools", "rg-batch", "--traits", "traits.tsv", "--reference",
                           "reference.tsv.gz", "--m", str(prior["M"]), "--n-blocks", str(prior["BLOCKS"]),
                           "--pairs", "all", "--out", "batch"])
    rg = {pair(r): float(r["rg"]) for r in read(folder/"batch"/"correlations.tsv")}
    assert set(rg) == set(itertools.combinations("ABCDEF", 2))
    rng = random.Random(159027)
    similarities = {}
    effects = []
    for name in ["X", "Y", "Z", "W"]:
        estimates = {}
        # The seventh trait is extra. A shared row is deliberately excluded.
        for t in "DAGCBFE":
            v = [rng.randint(-8, 8) for _ in range(36)]
            estimates[t] = v[:-1]
            effects.extend((name, t, f"g{i}", x, .01, "shared" if i == 35 else "non-shared")
                           for i, x in enumerate(v))
        similarities[name] = [spearmanr(estimates[a], estimates[b]).statistic for a, b in rg]
    prior["write"](folder/"effects.tsv.gz", "assay dx ID estimate FDR crossDis_cat", effects)
    for name in similarities:
        run(java, jar, folder, ["complexheatmap", "prepare-correlations", "--input", "effects.tsv.gz",
                                "--assay", name, "--out", name])
    prior["write"](folder/"assays.tsv", "assay file", [(k, k+"/raw.tsv") for k in similarities])
    args = ["ldsc-tools", "rg-expression", "--traits", "F,B,C,D,A,E",
            "--correlations", "batch/correlations.tsv"]
    run(java, jar, folder, args + ["--matrices", "assays.tsv", "--out", "compare"])
    results = read(folder/"compare"/"concordance.tsv")
    values = list(similarities.values())
    expected = dict(similarities, mean=np.mean(values, axis=0), median=np.median(values, axis=0))
    assert len(results) == len(expected)
    checks = {}
    for r in results:
        k = r["assay"] if r["scope"] == "assay" else r["scope"]
        assert k not in checks and r["status"] == "OK" and r["pairs_used"] == "15"
        checks[k] = float(r["spearman_rho"])
        assert abs(checks[k] - spearmanr(list(rg.values()), expected[k]).statistic) < 1e-12
    joined = read(folder/"compare"/"observations.tsv")
    assert len(joined) == 60
    for row in joined:
        assert float(row["rg"]) == rg[pair(row)]
        assert abs(float(row["rho"]) - similarities[row["assay"]][list(rg).index(pair(row))]) < 1e-12
    prior["write"](folder/"bad.tsv", "assay trait1 trait2 rho", [["X","A","B",.5],["X","B","A",.2]])
    prior["write"](folder/"undefined.tsv", "assay trait1 trait2 rho", [["X", a, b, "NA"] for a, b in rg])
    for path, code, status in [("absent", 3, "SKIP3"), ("bad", 2, "FAIL2"), ("undefined", 0, "NO_RESULT")]:
        run(java, jar, folder, args + ["--expression", path+".tsv", "--out", path], code)
        assert status in (folder/path/"WARNINGS.md").read_text(encoding="utf8")
        state = json.loads((folder/path/"analysis-status.json").read_text())
        assert state["exit_code"] == code and state["admitted_concordances"] == 0
        assert (folder/path/"concordance.tsv").exists() == (code == 0)
    return dict(jar_sha256=prior["sha"](jar), checked_assay_pairs=len(joined),
                concordances=checks, control_exits=dict(absent=3, duplicate=2, undefined=0))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", default="java")
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as name:
        result = check(args.java, args.jar.resolve(), Path(name))
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, allow_nan=False, indent=2)


if __name__ == "__main__":
    main()
