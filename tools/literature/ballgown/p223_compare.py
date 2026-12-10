"""Compare Ballgown expression measurements for the deposited P223 reads with two R package releases."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess

from native_qualify import MODES, metrics, sha
from p223_input_provenance import recipe, recipe_id, verified_manifest, verify_bam


def run(argv, log, env=None):
    with log.open("xb") as output:
        subprocess.run(argv, env=env, stdout=output, stderr=subprocess.STDOUT, check=True)


def qualify(stage, jar, libraries, output):
    if not __debug__:
        raise RuntimeError("Run without -O or PYTHONOPTIMIZE; the numerical comparator requires enabled assertions.")
    output.mkdir()
    inputs = json.loads((stage / "quant.json").read_text())
    if len(inputs) != 16 or any(r["pairs"] != 250_000 for r in inputs):
        raise ValueError("Require 250,000 paired spots in each of 16 public libraries")
    assay = stage / "samples.tsv"
    cohort = json.loads((stage / "samples.json").read_text())
    verified_manifest(stage, cohort, inputs)
    configuration = recipe(stage)
    for c, r in zip(cohort, inputs, strict=True):
        r["uncompressed_mate_sha256"], r["provenance"] = verify_bam(stage, c, r, configuration)
    input_provenance = dict(ordered_manifest_verified=True, primary_mates_verified=sum(
        r["provenance"]["primary_mates_verified"] for r in inputs), source_pairs=4_000_000, libraries=16,
        reference_recipe_sha256=recipe_id(configuration), reference_recipe=configuration, all_regional_records_verified=True)
    versions = {}
    modes = {}
    script = Path(__file__).with_name("native_reference.R")
    for version, library in libraries.items():
        direct = output / ("direct-" + version)
        env = dict(os.environ, R_LIBS_USER=str(library), LC_ALL="C", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        run(["Rscript", "--vanilla", script, assay, direct], output / ("direct-" + version + ".log"), env)
        versions[version] = (direct / "versions.txt").read_text().splitlines()
        if versions[version][1] != version:
            raise ValueError("Unexpected R package release")
    for feature, measures in MODES.items():
        for measure in measures:
            name = feature + "." + measure
            dest = output / ("java-" + name)
            run(["java", "-Xmx4g", "-jar", jar, "ballgown", "expression", "--samples", assay, "--feature", feature,
                 "--measure", measure, "--out", dest], output / (name + ".log"))
            matrix = dest / "expression.tsv"
            checks = {v: metrics(output / ("direct-" + v) / (name + ".tsv"), matrix) for v in libraries}
            with matrix.open() as f:
                reader = csv.reader(f, delimiter="\t")
                if next(reader)[1:] != [r["sample"] for r in inputs]:
                    raise ValueError("Matrix columns differ from GEO sample identifiers")
                positive = sum(float(x) > 0 for row in reader for x in row[1:] if x != "NA")
            if not positive and name in ("gene.FPKM", "transcript.FPKM", "exon.rcount", "intron.rcount"):
                raise ValueError("No observed expression or read-count signal: " + name)
            modes[name] = dict(comparisons=checks, positive_values=positive, matrix_sha256=sha(matrix))
    for version, library in libraries.items():
        for feature in ("gene", "transcript"):
            name = feature + ".FPKM"
            dest = output / ("package-" + version + "-" + name)
            run(["java", "-jar", jar, "ballgown", "expression-original", "--samples", assay, "--feature", feature,
                 "--measure", "FPKM", "--version", version, "--rscript", "/usr/bin/Rscript", "--r-library", library,
                 "--out", dest], output / (dest.name + ".log"))
            modes[name].setdefault("original_adapter_comparisons", {})[version] = metrics(
                output / ("direct-" + version) / (name + ".tsv"), dest / "expression.tsv")
    values = sum(m["comparisons"]["2.36.0"]["finite"] + m["comparisons"]["2.36.0"]["missing"] for m in modes.values())
    body = dict(status="PASS", public_study="GSE272900", jar_sha256=sha(jar),
                scope="First 250000 pairs per library. Whole-GRCh38 alignment and GENCODE v31 chromosome 22 quantification. "
                      "FPKM uses the chromosome-specific alignment input.",
                input_provenance=input_provenance, study_differential_expression_reproduced=False, total_pairs=4_000_000, libraries=16, inputs=inputs,
                alignment_records=sum(r["chromosome_alignment_records"] for r in inputs), r_versions=versions,
                modes=modes, matrix_values_per_R_version=values)
    (output / "qualification.json").write_text(json.dumps(body, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("stage", "jar", "r236", "r246", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    opts = parser.parse_args()
    qualify(opts.stage.resolve(), opts.jar.resolve(), {"2.36.0": opts.r236.resolve(), "2.46.0": opts.r246.resolve()}, opts.out.resolve())
