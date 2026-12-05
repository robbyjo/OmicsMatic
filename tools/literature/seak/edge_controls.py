"""Exercise an invariant score, one carrier, a genuinely extreme mixture tail and a failed logistic null."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import warnings

import numpy as np
import pandas as pd
from seak import scoretest


def invoke(run, source, dest, trait, extra=()):
    cmd = run + ["--samples", str(source / ("samples-" + trait + ".tsv")), "--scores", str(source / "scores.tsv"),
                 "--sets", str(source / "sets.tsv"), "--trait", trait, "--method", "auto", "--out", str(dest)] + list(extra)
    with dest.with_suffix(".log").open("wb") as f:
        code = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT).returncode
    result = dest / "results" if (dest / "results").is_dir() else dest
    return code, json.loads((result / "run.json").read_text()), list(csv.DictReader((result / "tests.tsv").open(), delimiter="\t"))


def main(a):
    d = a.work
    d.mkdir(parents=True, exist_ok=False)
    n = 240
    data = np.random.RandomState(4391)
    x, z = data.binomial(2, 0.2, n), data.binomial(2, 0.18, n)
    one = np.zeros(n)
    one[0] = 1
    y = 2.0 * x + z + data.normal(0, 0.35, n)
    ids = ["control-%d" % i for i in range(n)]
    scores = pd.DataFrame(dict(sample_id=ids, haplotype1=x, haplotype2=z, one_carrier=one, invariant=np.zeros(n)))
    scores.to_csv(d / "scores.tsv", sep="\t", index=False)
    pd.DataFrame([("strong", "haplotype1"), ("strong", "haplotype2"), ("one-carrier", "one_carrier"),
                  ("invariant", "invariant")], columns=["set_id", "feature_id"]).to_csv(d / "sets.tsv", sep="\t", index=False)
    pd.DataFrame(dict(sample_id=ids, phenotype=y)).to_csv(d / "samples-quantitative.tsv", sep="\t", index=False, float_format="%.17g")
    binary = (x > 0).astype(int)
    pd.DataFrame(dict(sample_id=ids, phenotype=binary, perfectly_separating=binary)).to_csv(d / "samples-binary.tsv", sep="\t", index=False)
    mixed = pd.DataFrame(dict(sample_id=ids, perfectly_separating=binary))
    mixed.to_csv(d / "conditional.tsv", sep="\t", index=False)
    (d / "map.tsv").write_text("set_id\tfeature_id\nstrong\tperfectly_separating\n")
    if a.jar:
        h = hashlib.sha256(a.jar.read_bytes()).hexdigest()
        if h != a.jar_sha256:
            raise ValueError("Qualifying JAR hash mismatch.")
        cmd = ["java", "-XX:ActiveProcessorCount=1", "-Xmx260m", "-jar", str(a.jar), "seak", "test", "--python", a.python]
    else:
        cmd = [a.python, str(a.score)]
    rc, report, rows = invoke(cmd, d, d / "quant", "quantitative")
    if rc != 0:
        raise ValueError("Original quantitative edge test failed.")
    by_name = {v["set_id"]: v for v in rows}
    ref = scoretest.ScoretestNoK(y, None)
    direct = {}
    for key, arr in (("strong", np.column_stack([x, z]).astype(float)), ("one-carrier", one[:, None]),
                     ("invariant", np.zeros((n, 1)))):
        original_p = float(ref.pv_alt_model(arr))
        if original_p < 0:
            original_p = float(ref.pv_alt_model(arr, method="saddle"))
        got = float(by_name[key]["p_value"])
        if not np.isclose(got, original_p, rtol=2e-9, atol=1e-32):
            raise ValueError("P-value differs from original on control " + key)
        direct[key] = {"original_p": original_p, "packaged_p": got, "method": by_name[key]["method"],
                       "status": by_name[key]["status"], "message": by_name[key]["message"]}
    rc, mixed_meta, _ = invoke(cmd, d, d / "mixed", "binary",
                              ["--condition", str(d / "conditional.tsv"), "--condition-sets", str(d / "map.tsv")])
    if rc != 0 or mixed_meta["status"] != "completed-with-warnings" or mixed_meta["reported_count"] != 2:
        raise ValueError("Partial null failure was not visible.")
    rc, failed, failed_rows = invoke(cmd, d, d / "failed", "binary", ["--covariates", "perfectly_separating"])
    if rc != (2 if a.jar else 0) or failed["status"] != "unreportable" or failed["reported_count"] or not failed["warnings"][0].startswith("UNREPORTABLE ANALYSIS"):
        raise ValueError("Whole-null failure was not retained with its required status.")
    if any(r["status"] != "unreportable" for r in failed_rows):
        raise ValueError("Original failure status missing for individual sets.")
    record = {"jar_sha256": a.jar_sha256, "test_data": "Constructed genotypes and phenotypes, 240 samples, seed 4391.",
              "original_quantitative": direct, "partial_logistic_failure": {"reported": 2, "unreportable": 1},
              "all_logistic_nulls_failed": {"reported": 0, "unreportable": len(failed_rows), "exit": rc,
                                           "warning": failed["warnings"][0]}}
    a.receipt.write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--python", required=True)
    p.add_argument("--score", type=Path)
    p.add_argument("--jar", type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--receipt", required=True, type=Path)
    main(p.parse_args())
