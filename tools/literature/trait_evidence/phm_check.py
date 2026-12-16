#!/usr/bin/env python3
"""Exercise the seven PHM commands with published studies and independent controls."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

TOOLS = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text())


def run(cmd, expected=0):
    call = subprocess.run([str(x) for x in cmd], capture_output=True, text=True,
                          env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    if call.returncode != expected:
        raise RuntimeError(f"{cmd[:5]} returned {call.returncode}, expected {expected}\n"
                           + call.stderr[-1600:] + call.stdout[-350:])
    return call.stdout


def helper(name, *args):
    return run([sys.executable, "-B", TOOLS / f"phm_{name}.py", *args])


def phm(a, out, command, *params, expected=0):
    run(["java", "-jar", a.jar, "phm", command, *params, "--out", out,
         "--no-log", "--no-config"], expected)
    if expected:
        assert not (out / "enrichment.tsv").exists(), out
    return out


def studies(a):
    work = a.out / "paper-inputs"
    work.mkdir()
    for name in ("41586_2024_8189_MOESM8_ESM.xls", "41586_2025_8771_MOESM3_ESM.xlsx",
                 "R021-article.pdf", "PMC12119359.1.pdf", "Endometriosis_fGWAS4_plot_results_R.ipynb"):
        shutil.copyfile(a.inputs / name, work / name)
    out = a.out / "studies"
    helper("study_verify", "--stage", work, "--jar", a.jar, "--sha256", a.sha256,
           "--out", out, "--exporter", TOOLS / "phm_study_workbooks.R")
    result = read(out / "study.json")
    for key, count in (("R021", 240), ("R035", 150)):
        row = result["studies"][key]
        assert row["rows"] == row["decisions_matching"] == count
    return result


def effects(a):
    out = a.out / "gwas"
    helper("study_gwas", "--jar", a.jar, "--jar-sha256", a.sha256, "--refs", a.inputs, "--out", out)
    result = read(out / "comparison.json")
    assert len(result["cases"]) == 7
    assert sum(len([k for k in v if k != "source_ci_vs_width"]) if name.startswith("R035-") else 1
               for name, v in result["cases"].items()) == 17
    return result


def adapter(a):
    comparison = helper("original_compare", a.inputs, a.out / "height", a.hm, "--jar", a.jar)
    result = json.loads(comparison.strip().splitlines()[-1])
    assert result["fitted_features"] == 28 and result["associations"] == 10997
    # Perturb one log BF at a time on a separate copy of the measured height input.
    height = a.out / "height"
    with (height / "associations.tsv").open() as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    column = rows[0].index("log_bf")
    original = {}
    for bf in (500, 600, 710):
        rows[1][column] = str(bf)
        sites = height / f"sites-{bf}.tsv"
        with sites.open("w") as stream:
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)
        args = ["--associations", sites, "--features", height / "features.tsv", "--cell-type", "muscle"]
        dest = phm(a, height / f"probe-{bf}", "enrich-original", *args, "--executable", a.hm)
        assert ("overflow" in (dest / "WARNINGS.md").read_text().lower()) == (bf == 710)
        original[bf] = dest / "original"
    for name in ("Pi1.bin", "feature_level.bin", "variant_level.bin", "log.txt"):
        assert digest(original[710] / name) == digest(original[500] / name)
    assert digest(original[600] / "log.txt") != digest(original[500] / "log.txt")
    native = phm(a, height / "native-710", "fit", *args, expected=2)
    assert "row 1" in (native / "WARNINGS.md").read_text().lower()
    result["perturbed_first_log_bf"] = dict(original_710_matches_500=True, original_600_distinct=True,
                                            original_overflow_warning=True, java_710_exit=2)
    return result


def native(a):
    full = a.out / "full"
    helper("native_verify", "prepare", a.inputs, full)
    results = {}
    for label in ("full", "ldlr", "moderate"):
        panel = a.out / label
        if label != "full":
            helper("native_verify", "subset", full, panel, label)
        stock = panel / "stock"
        helper("native_verify", "stock", panel, stock, a.hm)
        args = ["--features", panel / "features.tsv", "--associations", panel / "associations.tsv"]
        rna = phm(a, panel / "rna", "fit", *args, "--all", "true")
        binary = phm(a, panel / "binary", "fit", *args, "--cell-type", "Hepatocytes",
                     "--atac-column", "proximal", expected=0 if label == "moderate" else 2)
        results[label] = json.loads(helper("native_verify", "compare", panel, stock, rna, binary))
    assert sum(len(result["profiles"]) for result in results.values()) == 12
    phm(a, a.out / "missing-hm", "enrich-original", "--features", full / "features.tsv",
        "--associations", full / "associations.tsv", "--cell-type", "Hepatocytes",
        "--executable", a.out / "unavailable-executable", expected=3)
    profiles = [row for result in results.values() for row in result["profiles"]]
    assert sum(p.get("variants", 0) for p in profiles) == 208098
    assert sum(p.get("features", 0) for p in profiles) == 554
    assert sum(p.get("upstream_iterations") == -10000 for p in profiles) == 2
    return results

def regional(a):
    inputs = a.inputs
    design = a.out / "design"
    if a.design:
        design = a.design
    else:
        helper("benchmark_inputs", inputs, design)
    data = read(design / "selection.json")
    assert data["reference_samples"] == 96 and data["reference_variants"] == 470
    exp = phm(a, a.out / "expression", "prepare-expression", "--matrix", design / "expression.mtx.gz",
              "--cells", design / "cells.tsv.gz", "--genes", design / "features.txt",
              "--units", "log-normalized", "--tss", design / "tss-input.tsv")
    tss = exp / "tss.tsv"
    counts = a.out / "counts"
    helper("benchmark_counts", inputs / "OsteoLineage_IM_website.h5ad", design / "tss-input.tsv", a.jar, counts)
    result = {"selection": data, "counts": read(counts / "comparison.json")}
    for window in (500000, 50000):
        ld = phm(a, a.out / f"ld{window}", "ld-scores", "--dosages", design / "dosages.tsv.gz",
                 "--tss", tss, "--window", window)
        assoc = phm(a, a.out / f"assoc{window}", "prepare-associations", "--gwas", design / "gwas.tsv.gz",
                    "--se-from-p", "true", "--tss", tss, "--ld", ld / "ld.tsv", "--window", window)
        with (ld / "ld.tsv").open() as f, (assoc / "associations.tsv").open() as g:
            result[str(window)] = [sum(1 for _ in f) - 1, sum(1 for _ in g) - 1]
    assert result["50000"] == [536, 519] and result["500000"] == [4536, 4461]
    comparison = a.out / "regional"
    helper("benchmark_original", "--inputs", inputs, "--design", design, "--gwas", design / "gwas.tsv.gz",
           "--getrsq", a.getrsq, "--expression", exp, "--ld", ld, "--associations", assoc,
           "--output", comparison, "--require-exact-associations")
    result["control"] = read(comparison / "comparison.json")
    features = exp / "features.tsv"
    with features.open() as stream:
        groups = next(csv.reader(stream, delimiter="\t"))[1:-1]
    assert len(groups) == 6
    for i, cell in enumerate(groups):
        args = ["--associations", assoc / "associations.tsv", "--features", features, "--cell-type", cell]
        for command, extra in (("fit", []), ("enrich-original", ["--executable", a.hm])):
            dest = phm(a, a.out / f"{command}-{i}", command, *args, *extra, expected=2)
            report = (dest / "WARNINGS.md").read_text().lower()
            assert "converg" in report or "10000" in report, report
    result["unconverged_per_runtime"] = len(groups)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "jar", "out", "hm", "getrsq"):
        parser.add_argument("--" + key, type=lambda x: Path(x).absolute(), required=True)
    parser.add_argument("--design", type=lambda x: Path(x).absolute(), help="Prepared phm_benchmark_inputs.py directory")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--sha256", required=True)
    a = parser.parse_args()
    if not __debug__:
        parser.error("Checks require assertions. Run without -O.")
    scripts = {
        "getLDSC.sh": "58e8447238e0da9a86e06efa507dd27e8537ccbec24edbecad51277e993482c9",
        "collect.sh": "4266b7ff11914950229ace2c41dec66a011c0d0f83ab26ea388a6d6840acab9c",
    }
    for name, expected in scripts.items():
        if digest(a.inputs / name) != expected:
            parser.error(f"Original script differs from the pinned release. Restore {name}.")
    if digest(a.jar) != a.sha256:
        parser.error("Package checksum differs.")
    a.out.mkdir(parents=True, exist_ok=False)
    checks = [studies, effects, adapter, native, regional]
    result = {"jar_sha256": a.sha256, "checker_sha256": digest(Path(__file__))}

    def run_one(check):
        data = check(a)
        (a.out / f"{check.__name__}.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        return check.__name__, data

    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:
        result.update(pool.map(run_one, checks))
    (a.out / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("Passed studies, GWAS conversions, original adapter, native models and regional LD checks.")


if __name__ == "__main__":
    main()
