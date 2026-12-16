"""Compare the packaged native quantitative-trait scan with retained 07Mar2010 original outputs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def compare(jar, reference, output):
    output.mkdir(parents=True, exist_ok=False)
    report = {"package_sha256": digest(jar), "original_release": "beta-07Mar2010", "cases": []}
    for method in ("bn", "ibs"):
        source = reference / ("beta-07Mar2010-" + method)
        matrix, = source.glob("*.kinf")
        for design in ("plain", "adjusted", "missing", "quantitative"):
            product = output / (method + "-" + design)
            phenotype = reference / ("phenotype-missing.txt" if design == "missing" else "phenotype.txt")
            prefix = "quantitative" if design == "quantitative" else "reference"
            command = ["java", "-jar", str(jar), "emmax", "assoc", "--tped", str(reference / (prefix + ".tped")),
                       "--tfam", str(reference / (prefix + ".tfam")), "--kinship", str(matrix),
                       "--pheno", str(phenotype), "--out", str(product), "--no-config", "--no-log"]
            if design == "adjusted":
                command.extend(["--covariates", str(reference / "covariates.txt")])
            if design == "quantitative":
                command.extend(["--predictor-format", "quantitative"])
            run = subprocess.run(command, capture_output=True, text=True, timeout=120)
            if run.returncode:
                raise ValueError((design, run.stderr[-600:]))
            original_ps = source / (design + ".ps")
            original_reml = source / (design + ".reml")
            expected = [line.split() for line in original_ps.read_text().splitlines()]
            with (product / "association.tsv").open() as handle:
                actual = list(csv.DictReader(handle, delimiter="\t"))
            assert len(expected) == len(actual) == (5 if design == "quantitative" else 96)
            beta_error, p_error, singular = [], [], []
            for (marker, effect, p), row in zip(expected, actual, strict=True):
                assert marker == row["marker"]
                if row["status"] == "singular":
                    assert marker == "mark096" and float(p) == float(row["p_value"]) == 1
                    assert math.isnan(float(row["beta"]))
                    singular.append({"marker": marker, "original_beta": effect, "native_beta": "NaN", "p": 1})
                else:
                    assert row["status"] == "tested"
                    beta_error.append(abs(float(effect) - float(row["beta"])))
                    p_error.append(abs(float(p) - float(row["p_value"])))
            with (product / "variance-components.tsv").open() as handle:
                fit = list(csv.DictReader(handle, delimiter="\t"))[0]
            old_fit = list(map(float, original_reml.read_text().splitlines()))
            assert len(old_fit) == len(fit) == 6
            error = {k: abs(float(v) - previous) / max(1, abs(previous))
                     for (k, v), previous in zip(fit.items(), old_fit, strict=True)}
            item = {"method": method, "design": design, "rows": len(actual), "estimable": len(beta_error),
                    "max_abs_beta": max(beta_error), "max_abs_p": max(p_error), "singular": singular,
                    "null_fit_scaled_errors": error, "kinship_sha256": digest(matrix),
                    "original_ps_sha256": digest(original_ps), "original_reml_sha256": digest(original_reml),
                    "native_ps_sha256": digest(product / "association.tsv"),
                    "native_reml_sha256": digest(product / "variance-components.tsv")}
            report["cases"].append(item)
    report["thresholds"] = {"max_abs_beta": 1e-7, "max_abs_p": 1e-7, "null_fit_scaled": 1e-7}
    report["passed"] = all(c["estimable"] == (5 if c["design"] == "quantitative" else 95)
                           and len(c["singular"]) == (0 if c["design"] == "quantitative" else 1) and c["max_abs_beta"] <= 1e-7
                           and c["max_abs_p"] <= 1e-7 and max(c["null_fit_scaled_errors"].values()) <= 1e-7
                           for c in report["cases"])
    (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    if not report["passed"]:
        raise ValueError("Native scan differs from the original; inspect comparison.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True, help="direct-reference from emmax_original_controls.py")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    compare(args.jar.resolve(), args.reference.resolve(), args.out.resolve())
