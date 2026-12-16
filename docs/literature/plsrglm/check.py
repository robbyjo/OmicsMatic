"""Reproduce the four R037 comparisons and check the null selection and failure paths."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(actual, expected):
    first, second = rows(actual), rows(expected)
    if not first or len(first) != len(second):
        raise ValueError(f"Unexpected row count in {actual.name}")
    error = 0.0
    for a, b in zip(first, second):
        if actual.name != "components.tsv" and list(a) != list(b):
            raise ValueError(f"Unexpected header in {actual.name}")
        for key, x, y in zip(a, a.values(), b.values(), strict=True):
            if key == "id":
                if x != y:
                    raise ValueError("Sample order differs")
                continue
            if not math.isclose(float(x), float(y), rel_tol=1e-8, abs_tol=1e-9):
                raise ValueError(f"{actual.name} {key} differs: {x} vs {y}")
            error = max(error, abs(float(x) - float(y)))
    return error


def run(args, work):
    library = args.library.resolve()
    rscript = args.rscript.resolve()
    env = dict(os.environ, R_LIBS_USER=str(library))
    verifier = Path(__file__).resolve().with_name("verify.R")
    subprocess.run([rscript, "--vanilla", verifier], cwd=work, env=env, check=True)
    command = ["java", "-jar", args.jar.resolve(), "plsrglm", "--no-config", "--no-log"]

    def fit(folder, source, label, k, code=0, lib=library):
        result = folder / label
        process = subprocess.run(command + [
            "--input", source, "--covariates", folder / "covariates.tsv",
            "--max-components", str(k), "--rscript", rscript, "--library", lib,
            "--out", result], cwd=work, env=env, capture_output=True, text=True, errors="replace")
        message = process.stdout + process.stderr
        if process.returncode != code or (code and {2: "FAIL2", 3: "SKIP3"}[code] not in message):
            raise RuntimeError(f"Unexpected exit {process.returncode} at {label}\n{message}")
        if code and (result / "results.tsv").exists():
            raise ValueError("Failed or skipped run produced a result")
        return result

    report = {}
    for name in ("strong", "weak", "binary", "confounded"):
        folder = work / name
        target = fit(folder, folder / "scores.tsv", "actual", 6)
        report[name] = dict(
            aic_error=compare(target / "aic.tsv", folder / "path.tsv"),
            component_error=compare(target / "components.tsv", folder / "reference.tsv"),
            summary_error=compare(target / "results.tsv", folder / "expected.tsv"),
            values=rows(target / "results.tsv")[0])

    folder = work / "weak"
    data = rows(folder / "scores.tsv")
    for filename, mode in [("constant", "constant"), ("duplicated", "duplicate"), ("null", "null")]:
        with (folder / (filename + ".tsv")).open("w", encoding="utf-8") as stream:
            stream.write("id\toutcome\tscore1\tscore2\n")
            for i, row in enumerate(data):
                sample = data[0]["id"] if mode == "duplicate" else row["id"]
                x = 1 if mode == "constant" else row["score1"]
                stream.write(f"{sample}\t{row['outcome']}\t{x}\t{row['score2']}\n")
    fit(folder, folder / "constant.tsv", "unstable", 1, 2)
    fit(folder, folder / "duplicated.tsv", "bad-ids", 1, 2)
    fit(folder, folder / "scores.tsv", "skip", 1, 3, folder / "absent")
    result = fit(folder, folder / "null.tsv", "intercept", 1)
    row = rows(result / "results.tsv")[0]
    if [float(row[key]) for key in ("components", "lr", "df", "p_value", "partial_cox_snell_r2")] != [0, 0, 0, 1, 0]:
        raise ValueError(f"Unexpected null path {row}")
    return dict(scenarios=report, zero_components=row, constant=2, duplicate=2, missing_library=3)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "rscript", "library"):
        parser.add_argument(name, type=Path)
    with tempfile.TemporaryDirectory() as directory:
        print(json.dumps(run(parser.parse_args(), Path(directory)), indent=2))
