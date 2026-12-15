#!/usr/bin/env python3
"""Repeat the SHAPEIT4, THORIN and GEL study controls through the normal OmicsMatic JAR."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys

MODES = ("prefiltered", "paper", "tutorial")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def checked(command, cwd=None, expected=0):
    result = subprocess.run([str(item) for item in command], cwd=cwd, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode != expected:
        raise RuntimeError(f"{command[0]} returned {result.returncode}, expected {expected}:\n{result.stdout[-2400:]}")
    return result.stdout


def verify_phase(args, dest):
    dest.mkdir()
    for cohort in ("ASA", "UKB"):
        shutil.copytree(args.phase_input / cohort, dest / cohort)
    common = [sys.executable, "-B", args.phase_runner, dest, args.shapeit_runtimes, args.phase_comparator]
    checked(common)
    checked([*common, "--jar", args.jar])
    controls = json.loads((dest / "direct/results.json").read_text())
    actual = json.loads((dest / "packaged/results.json").read_text())
    if set(controls) != set(actual) or len(actual) != 6:
        raise ValueError("Expected six original executable comparisons")
    for key, result in actual.items():
        source = controls[key]
        for field in ("phased_gt_sha256", "markers"):
            if result[field] != source[field]:
                raise ValueError(f"Phased markers or genotypes differ in {key}")
        for reference in ("parents", "release"):
            native, original = result[reference], source[reference]
            if not native["packaged_evaluator_checked"]:
                raise ValueError(f"Missing independent evaluation in {key}")
            for field in ("individuals", "counts", "rate"):
                if native[field] != original[field]:
                    raise ValueError(f"Phase accuracy differs in {key}/{reference}/{field}")
    return actual


def encoder_comparator(source):
    spec = importlib.util.spec_from_file_location("study_encoder_comparison", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.compare_encoder


def verify_dosage(args, dest, java):
    dest.mkdir()
    compare = encoder_comparator(args.encoder_comparator)
    results = {}
    for mode in MODES:
        original = dest / "author" / mode
        original.mkdir(parents=True)
        checked([args.encoder_python, args.encoder, "-i", args.encoder_input / (mode + ".vcf.gz"),
                 "-p", args.encoder_input / "assignments.tsv", "-o", original / "source"])
        native = dest / "normal" / mode
        checked([*java, "impute5", "parental-dosage", "--vcf", args.encoder_input / "prefiltered.vcf.gz",
                 "--assignments", args.encoder_input / "assignments.tsv", "--filter", mode, "--out", native,
                 "--no-config", "--no-log"])
        results[mode] = {role: compare(dest, mode, role) for role in ("maternal", "paternal", "differential")}
    return results


def verify_panel(args, dest, java):
    dest.mkdir()
    tsv = dest / "measurements.tsv"
    direct = [sys.executable, "-B", args.gel_checker, "--table6", args.gel_table6, "--table7", args.gel_table7]
    checked([*direct, "--write-input", tsv])
    results = {}
    for limit in ("0.3", "0.8", "0.9"):
        native = dest / ("cutoff-" + limit)
        checked([*java, "impute5", "panel-summary", "--input", tsv, "--info-cutoff", limit, "--out", native,
                 "--no-config", "--no-log"])
        report = json.loads(checked([*direct, "--package-output", native, "--info-cutoff", limit]))
        results[limit] = report["normal_cli_comparison"]
    return results


def verify_skip(args, dest, java):
    results = {}
    for version in ("1.1.4", "1.1.5", "1.2.1"):
        out = dest / ("skip-" + version)
        command = [*java, "impute5", "impute-original", "--reference", args.phase_input / "ASA/release.vcf.gz",
                   "--target", args.phase_input / "ASA/target.vcf.gz", "--region", "chr22:30000001-31000000",
                   "--expected-version", version, "--executable", dest / "absent-impute5", "--out", out,
                   "--no-config", "--no-log"]
        checked(command, expected=3)
        status = json.loads((out / "analysis-status.json").read_text())
        warning = (out / "WARNINGS.md").read_text()
        if status["exit_code"] != 3 or not warning.strip() or (out / "imputed.vcf.gz").exists():
            raise ValueError(f"Missing executable handling failed for {version}")
        results[version] = {"exit_code": 3, "warning_file": True, "imputed_output": False}
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    tools = Path(__file__).resolve().parents[1]
    for name in ("jar", "phase-input", "shapeit-runtimes", "encoder-input", "encoder", "gel-table6", "gel-table7", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    for name, filename in (("phase-runner", "shapeit4_study_run.py"), ("phase-comparator", "shapeit4_study_compare.py"),
                           ("encoder-comparator", "impute5_study_compare.py"), ("gel-checker", "impute5/verify_gel_tables.py")):
        parser.add_argument("--" + name, type=Path, default=tools / filename)
    parser.add_argument("--encoder-python", default=sys.executable, help="Python with BioPython and NumPy for the authors' THORIN script")
    args = parser.parse_args()
    for name, value in vars(args).items():
        if isinstance(value, Path):
            setattr(args, name, value.resolve())
    args.out.mkdir(parents=True, exist_ok=False)
    java = ["java", "-Xmx1g", "-jar", args.jar]
    result = {"jar_sha256": digest(args.jar)}
    result["shapeit4"] = verify_phase(args, args.out / "phase")
    result["parental_dosage"] = verify_dosage(args, args.out / "dosage", java)
    result["panel_summary"] = verify_panel(args, args.out / "panel", java)
    result["missing_impute5"] = verify_skip(args, args.out, java)
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(f"Verified six phasing runs, twelve accuracy assessments, nine dosage files and three panel thresholds ({result['jar_sha256']})")


if __name__ == "__main__":
    main()
