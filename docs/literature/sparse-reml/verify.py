"""Compare native sparse-reml with the original quantitative-trait R function."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile


def read(file):
    with file.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check(jcommand, folder, dest):
    dest.mkdir()
    result = {}
    cases = [("example", "ACE", "ML", "source")]
    for model in ("AE", "AAE", "AME", "ACE"):
        for algorithm in ("ML", "AI-REML"):
            for threshold in ("paper", "source"):
                cases.append(("-".join((model, algorithm, threshold)), model, algorithm, threshold))
    for label, model, algorithm, threshold in cases:
        if label == "example":
            grm, phen, covar = "Example_data", "Example_data.pheno.txt", "Example_data.covar.txt"
        else:
            grm, phen, covar = "panel", model + ".phen", "panel.cov"
        out = dest / label
        command = [*jcommand, "--grm", grm, "--pheno", phen, "--covar", covar,
                   "--model", model, "--algorithm", algorithm, "--threshold", threshold,
                   "--out", out]
        proc = subprocess.run(command, cwd=folder, capture_output=True, text=True)
        if proc.returncode:
            raise RuntimeError(f"{label} failed\n{proc.stdout}\n{proc.stderr}")
        main, = read(out / "results.tsv")
        if (main["algorithm"], main["model"]) != (algorithm, model):
            raise ValueError("Wrong model")
        values = [main[k] for k in ("n", "parameters", "log_likelihood", "bic", "aic",
                                    "phenotypic_variance", "phenotypic_se")]
        components = read(out / "components.tsv")
        for row in components:
            values.extend((row["estimate"], row["se"]))
        for row in components:
            if row["fraction"] != "NA":
                values.extend((row["fraction"], row["fraction_se"]))
        if [components[0]["fraction"], components[0]["fraction_se"]] != [main["h2"], main["h2_se"]]:
            raise ValueError("Additive fraction differs from summary")
        values.extend(row["covariance"] for row in read(out / "covariance.tsv"))
        values.extend(row["estimate"] for row in read(out / "fixed.tsv"))
        expected = (folder / (label + ".txt")).read_text().split()
        history = read(out / "history.tsv")
        iterations, k = int(main["iterations"]), len(components)
        if len(history) != iterations*k:
            raise ValueError("Incomplete iterations")
        for i in range(iterations):
            group = history[i*k:(i+1)*k]
            values.extend((group[0]["iteration"], group[0]["log_likelihood"]))
            values.extend(r["estimate"] for r in group)
        expected.extend((folder / (label + ".history")).read_text().split())
        errors = []
        for i, (a, b) in enumerate(zip(map(float, values), map(float, expected), strict=True)):
            if not math.isfinite(a) or not math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-9):
                raise ValueError(f"{label} differs at {i}: {a} vs {b}")
            errors.append(abs(a-b))
        result[label] = dict(n=int(main["n"]), pairs=int(main["pairs"]), iterations=iterations,
                             numeric_checks=len(errors), max_abs_error=max(errors), h2=float(main["h2"]),
                             se=float(main["h2_se"]), h2_error=errors[7 + 2*k], se_error=errors[8 + 2*k])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("jar", type=Path)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    for file, digest in [
            ("sparseREML_v0.6_toshare.R", "5fd212a7ec9c818a9fb77dcc90850b499909c70e316c90ec9d6217a8a0c5f11a"),
            ("Example.R", "313d5e18f8ea32b8c586f2145fcdccb867350a2057e411bf043887ca5446755a")]:
        if hashlib.sha256((args.source / file).read_bytes()).hexdigest() != digest:
            raise ValueError("Restore the pinned source " + file)
    with tempfile.TemporaryDirectory() as name:
        directory = Path(name)
        ref = Path(__file__).resolve().with_name("reference.R")
        subprocess.run([args.rscript, "--vanilla", ref, args.source.resolve()], cwd=directory, check=True)
        command = ["java", "-Xmx1600m", "-jar", args.jar.resolve(), "sparse-reml", "--no-config", "--no-log"]
        print(json.dumps(check(command, directory, directory / "native"), indent=2))
