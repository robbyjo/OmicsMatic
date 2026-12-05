"""Run the packaged MSstats DDA comparisons against independently fitted R objects."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import zipfile

CASES = {"spike-none": ("spike", "none", "factor"),
         "spike-equalizeMedians": ("spike", "equalizeMedians", "factor"),
         "spike-quantile": ("spike", "quantile", "factor"),
         "spike-character": ("spike", "none", "character"),
         "mouse-paired": ("mouse-paired", "equalizeMedians", "character"),
         "mouse-independent-control": ("mouse-independent-control", "equalizeMedians", "character")}


def run(directory, jar, rscript, library, report_only=False, spike_only=False):
    directory = directory.resolve()
    jar = jar.resolve()
    scripts = Path(__file__).resolve().parent
    env = dict(os.environ, R_LIBS_USER=str(library.resolve()), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    selected = {name: settings for name, settings in CASES.items()
                if not spike_only or settings[0] == "spike"}

    def execute(command, name):
        with (directory / (name + ".log")).open("xb") as log:
            subprocess.run(command, cwd=directory, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)

    if not report_only:
        for name in ["direct", "packaged", "reports"]:
            (directory / name).mkdir()
        preparations = [("spike", "spike-factor")]
        if not spike_only:
            preparations.append(("mouse", "mouse-input"))
        for dtype, output in preparations:
            cmd = [rscript, "--vanilla", scripts / "original_inputs.R", dtype, output]
            if dtype == "mouse":
                cmd.append("originals")
            execute(cmd, "prepare-" + dtype)
        for name, (sample, norm, cls) in selected.items():
            inputs = Path("spike-factor" if sample == "spike" else "mouse-input") / sample
            direct = "spike-none" if name == "spike-character" else name
            if direct == name:
                execute([rscript, "--vanilla", scripts / "original_direct.R", inputs, norm,
                         Path("direct") / direct], name + "-direct")
            execute(["java", "-jar", jar, "msstats", "dda", "--features", inputs / "features.tsv",
                     "--contrasts", inputs / "contrasts.tsv", "--normalization", norm,
                     "--condition-class", cls, "--rscript", rscript, "--r-library", library.resolve(),
                     "--out", Path("packaged") / name], name + "-cli")
            execute([rscript, "--vanilla", scripts / "compare_original.R", Path("direct") / direct,
                     Path("packaged") / name / "results", name, Path("reports") / (name + ".json")], name + "-compare")
        if not spike_only:
            independent = "mouse-independent-control"
            execute(["java", "-jar", jar, "msstats", "compare-native", "--runs",
                     Path("packaged") / independent / "results/protein-runs.tsv", "--contrasts",
                     Path("mouse-input") / independent / "contrasts.tsv", "--out", "packaged/mouse-independent-native"],
                    "mouse-independent-native")
            execute([rscript, "--vanilla", scripts / "mouse_comparison.R", ".", "MOUSE-COMPARISON.json", jar],
                    "mouse-comparison")

    def aggregate(z):
        return {"numeric_max_abs_difference": max((v["max_abs"] for v in z.values() if v["kind"] == "numeric"), default=0),
                "finite_numeric_differences": sum(v.get("literal_differences", 0) for v in z.values()),
                "numeric_outside_tolerance": sum(v.get("outside_tolerance", 0) for v in z.values()),
                "nonfinite_mismatches": sum(v.get("nonfinite_mismatches", 0) for v in z.values()),
                "categorical_differences": {k: v["differences"] for k, v in z.items() if v.get("differences", 0)},
                "columns_checked": list(z)}

    cases = {}
    for name in selected:
        z = json.loads((directory / "reports" / (name + ".json")).read_text())
        result = {k: z[k] for k in ["status", "rows", "condition_class", "warnings", "model_classes",
                  "original_singular_fits", "original_issue_rows", "issue_counts", "usable_comparisons", "artifacts_verified"]}
        for table in ["features", "protein_runs", "contrasts"]:
            result[table] = {kind: aggregate(z[table][kind]) for kind in ["objects", "tsv"]}
        result["models"] = aggregate(z["models"])
        result["model_qc"] = aggregate(z["model_qc"])
        cases[name] = result
    with zipfile.ZipFile(jar) as release:
        worker = release.read("org/jlinalg/omics/msstats/workflow.R")
    jar_sha = hashlib.sha256()
    with jar.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            jar_sha.update(block)
    out = {"jar_sha256": jar_sha.hexdigest(), "workflow_r_sha256": hashlib.sha256(worker).hexdigest(),
           "msstats_version": "4.8.7", "msstatsconvert_version": "1.10.5",
           "absolute_tolerance": 1e-10, "relative_tolerance": 1e-10,
           "cases": cases}
    if not spike_only:
        out["mouse_comparison"] = "MOUSE-COMPARISON.json"
    filename = "SPIKEIN-PACKAGED.json" if spike_only else "ORIGINAL-COMPARISON.json"
    (directory / filename).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("jar", type=Path)
    parser.add_argument("rscript")
    parser.add_argument("library", type=Path)
    parser.add_argument("--report-only", action="store_true")
    parser.add_argument("--spike-only", action="store_true", help="Only use the six-protein distributed software standard")
    args = parser.parse_args()
    run(args.work, args.jar, args.rscript, args.library, args.report_only, args.spike_only)
