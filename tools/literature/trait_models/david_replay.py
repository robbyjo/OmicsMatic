"""Rebuild study projections and check the local DAVID readers and statistics against independent controls."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


def digest(path):
    data = hashlib.sha256()
    with path.open("rb") as fp:
        for block in iter(lambda: fp.read(1 << 20), b""):
            data.update(block)
    return data.hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "rscript", "inputs", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--expected-sha256", required=True)
    p.add_argument("--scripts", type=Path, default=Path(__file__).resolve().parents[1])
    args = p.parse_args()
    if not __debug__:
        p.error("Keep Python assertions enabled during qualification.")
    if digest(args.jar) != args.expected_sha256:
        p.error("The JAR changed. Select the intended package and retry.")
    if not args.rscript.is_file():
        p.error("Supply the Rscript for the locked RDAVIDWebService environment.")
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    scripts = args.scripts.resolve()
    jar, rscript = args.jar.absolute(), args.rscript.absolute()
    inputs, out = args.inputs.resolve(), args.out.resolve()
    out.mkdir(parents=True)
    def run(name, *params):
        program = scripts / ("david_" + name)
        prefix = [rscript, "--vanilla"] if name.endswith(".R") else [sys.executable, "-B"]
        subprocess.run([*prefix, program, *params], check=True)

    # Source workbooks are kept intact, with no edits to gene strings or missing values.
    p98, p103 = out / "P098", out / "P103"
    tables, independent = p98 / "tables", p98 / "independent"
    independent.mkdir(parents=True)
    run("p098_extract.py", inputs / "P098/supp.xlsx", tables)
    run("p098_reference.R", tables / "terms.tsv", independent / "probabilities.tsv")
    run("p098_figure.py", inputs / "P098/paper.pdf", tables / "clusters.tsv", independent / "figure.json")
    run("p098_audit.py", tables, independent, independent / "margins.tsv", independent / "results.json")
    run("p098_provenance.py", tables / "terms.tsv", inputs / "P098-ANNOTATION", independent / "ontology.json")
    run("p098_packaged.py", "--jar", jar, "--rscript", rscript,
        "--tables", tables, "--independent", independent, "--out", p98 / "packaged")

    prepared = p103 / "prepared"
    run("p103_prepare.py", inputs / "P103/41588_2025_2400_MOESM3_ESM.xlsx", prepared)
    run("p103_reference.R", prepared, p103 / "reference")
    run("p103_figure.py", inputs / "P103/PMC12695638.1.pdf", prepared, p103 / "figure.json")
    for mode in ("native", "original"):
        run("p103_run.py", "--stage", p103, "--jar", jar, "--mode", mode, "--rscript", rscript)

    reports = inputs / "ORIGINAL"
    run("original_controls.py", "--jar", jar, "--rscript", rscript, "--references", reports,
        "--out", out / "readers", "--receipt", out / "readers.json")
    run("native_controls.py", "--jar", jar, "--reports", reports,
        "--example", reports / "DAVID_clustering_example.doc", "--output", out / "native",
        "--receipt", out / "native.json")
    run("native_human.py", "compare", "--jar", jar, "--reference", inputs / "NATIVE-HUMAN",
        "--output", out / "human", "--receipt", out / "human.json")

    no_runtime = out / "missing-client"
    check = subprocess.run(["java", "-jar", jar, "david", "read-chart-original",
                            "--input", reports / "functionalAnnotationChartReport1.tab",
                            "--rscript", out / "absent-Rscript", "--out", no_runtime,
                            "--no-log", "--no-config"], capture_output=True, text=True)
    if (check.returncode != 3 or (no_runtime / "chart.tsv").exists() or
            load(no_runtime / "analysis-status.json")["status"] != "skipped"):
        raise RuntimeError(f"Unexpected missing-client response {check.returncode}, {check.stderr[-600:]}")
    (out / "runtime-check.json").write_text(json.dumps({
        "jar_sha256": args.expected_sha256, "missing_rscript_exit": check.returncode,
        "chart_created": False, "historical_service_invoked": False}, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
