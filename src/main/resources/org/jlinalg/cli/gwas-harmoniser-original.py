#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run an independently installed, verified GWAS Catalog harmoniser v1.1.12."""
import argparse
import csv
import gzip
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

REVISION = "9151eef7e99cba7b30393ba98a2b0781979e3876"
SOURCE_SHA256 = "f0b8b2621de9b3b8740fc7c835c1064484caa8a11524c1fb735b0badc3df2170"
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
RELEASE = "v1.1.12"


class Missing(Exception):
    """A required input or runtime is unavailable."""


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def source_digest(source):
    result = hashlib.sha256()
    if not (source / "main.nf").is_file():
        raise Missing("Supply --source pointing to an extracted v1.1.12 release")
    for path in sorted(source.rglob("*")):
        rel = path.relative_to(source)
        selected = rel.as_posix() in {"nextflow.config", "main.nf"} or (
            rel.parts[0] in {"bin", "config", "modules", "workflows", "subworkflows"}
            and path.suffix in {".py", ".sh", ".nf", ".config"})
        if selected and path.is_file():
            if path.is_symlink():
                raise ValueError("Restore the original release source files before execution")
            result.update((rel.as_posix() + "\0" + digest(path) + "\n").encode())
    if result.hexdigest() != SOURCE_SHA256:
        raise ValueError("Source digest differs from the pinned release. Install v1.1.12 from the recorded commit")


def require(path):
    if not path.is_file():
        raise Missing("Restore the required file " + str(path))
    return path


def executable(name):
    result = shutil.which(name)
    if result is None:
        raise Missing("Install " + name + " or supply its executable path")
    return result


def open_input(path):
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else path.open(encoding="utf-8", newline="")


def checked(command, folder, env, logfile, capture=False):
    with logfile.open("a", encoding="utf-8") as log:
        proc = subprocess.run(list(map(str, command)), cwd=folder, env=env, stderr=log,
                              stdout=subprocess.PIPE if capture else log, text=True)
    if proc.returncode:
        with logfile.open("rb") as handle:
            handle.seek(max(0, logfile.stat().st_size - 2200))
            tail = handle.read().decode("utf-8", "replace").strip()
        if "ModuleNotFoundError" in tail or "command not found" in tail:
            raise Missing("An original runtime dependency is unavailable. Run install_original.sh. " + tail[-600:])
        raise ValueError("Original " + str(command[1] if len(command) > 1 else command[0]) +
                         " exited " + str(proc.returncode) + ". Last upstream message: " + tail[-900:])
    return proc.stdout.strip() if capture else None


def prepare_aligned(input_path, output):
    with open_input(input_path) as src, output.open("w", encoding="utf-8", newline="") as dst:
        header = src.readline().rstrip("\r\n").split("\t")
        required = {"chromosome", "base_pair_location", "other_allele", "effect_allele"}
        if not required.issubset(header) or "" in header or len(header) != len(set(header)):
            raise ValueError("Supply a tab-delimited GWAS-SSF file with distinct headers and chromosome, base_pair_location, effect_allele, other_allele")
        append = "hm_coordinate_conversion" not in header
        dst.write("\t".join(header + (["hm_coordinate_conversion"] if append else [])) + "\n")
        rows = 0
        for rows, line in enumerate(src, 1):
            raw = line.rstrip("\r\n")
            if raw.count("\t") + 1 != len(header):
                raise ValueError("Column count changed at GWAS-SSF data row " + str(rows))
            dst.write(raw + ("\tprovided" if append else "") + "\n")
        if not rows:
            raise ValueError("GWAS-SSF contains no data rows")
    return rows


def aligned(args, work, env, log, warnings, inputs):
    ref = args.reference
    inputs.update(vcf=require(ref), vcf_index=require(Path(str(ref) + ".tbi")))
    inputs_before = fingerprints(inputs)
    merged = work / "aligned.tsv"
    rows = prepare_aligned(args.sumstats, merged)
    scripts = args.source / "bin"
    def run_script(script, *arguments, capture=False):
        return checked([sys.executable, scripts / script, *arguments], work, env, log, capture)
    def mapper_tags(flag):
        return shlex.split(run_script("utils.py", "-f", merged, flag, capture=True))
    core = ["--sumstats", merged, "--vcf", ref, "--coordinate", "1-based", "--na_rep_in", "#NA", "--na_rep_out", "#NA"]
    run_script("main_pysam.py", *core, *mapper_tags("-strand_count_args"), "--strand_counts", work / "all.sc")
    counts = args.out / "full-counts.tsv"
    run_script("sum_strand_counts_nf.py", "-i", work, "-o", counts, "-t", str(args.threshold))
    with counts.open() as stream:
        votes = dict(csv.reader(stream, delimiter="\t"))
    mode = votes["palin_mode"] if args.palin_mode == "consensus" else args.palin_mode
    run_script("main_pysam.py", *core, *mapper_tags("-harm_args"), "--palin_mode", mode,
               "--af_vcf_field", args.af_vcf_field, "--infer_maf_threshold", str(args.infer_maf_threshold),
               "--hm_sumstats", args.out / "harmonised.tsv", "--hm_statfile", args.out / "hm-statistics.tsv.gz")
    with gzip.open(args.out / "hm-statistics.tsv.gz", "rt") as stream:
        codes = {int(row["hm_code"]): int(row["count"]) for row in csv.DictReader(stream, delimiter="\t")}
    if sum(codes.values()) != rows:
        raise ValueError("Original harmonisation counts differ from the input record count")
    unresolved = sum(n for code, n in codes.items() if code == 9 or code >= 14)
    if unresolved:
        warnings.append(f"{unresolved} of {rows} records could not be harmonised. Review hm_code in harmonised.tsv and the explanations in hm-statistics.tsv.gz.")
    return {"palin_mode": mode, "consensus_mode": votes["palin_mode"], "rows": rows, "unresolved": unresolved,
            "af_vcf_field": args.af_vcf_field, "infer_maf_threshold": args.infer_maf_threshold}, inputs_before


def workflow(args, work, env, log, warnings, inputs):
    if os.name != "posix":
        raise Missing("Run the original Nextflow workflow on a Linux host with bash and HTSlib tools")
    nextflow = Path(executable(args.nextflow)).resolve()
    for name in ("bgzip", "tabix"):
        executable(name)
    chromosomes = args.chromosomes.split(",")
    if any(chrom not in CHROMOSOMES for chrom in chromosomes) or len(set(chromosomes)) != len(chromosomes):
        raise ValueError("--chromosomes must list distinct chromosome IDs 1 through 22, X, Y or MT")
    inputs["metadata"] = require(args.metadata)
    for chrom in chromosomes:
        for suffix in ("parquet", "vcf.gz", "vcf.gz.tbi"):
            name = f"homo_sapiens-chr{chrom}.{suffix}"
            inputs[name] = require(args.reference / name)
    inputs_before = fingerprints(inputs)
    ref = work / "reference"
    ref.mkdir()
    for name in inputs:
        if name.startswith("homo_sapiens-"):
            (ref / name).symlink_to(inputs[name])
    # Nextflow incorporates accession names in shell paths. Stage only a portable identifier.
    match = re.search(r"GCST[0-9]+", args.sumstats.name.split(".")[0])
    study = match.group() if match else "study"
    data = work / (study + ".tsv")
    with open_input(args.sumstats) as src, data.open("w", encoding="utf-8", newline="") as dst:
        shutil.copyfileobj(src, dst)
    Path(str(data) + "-meta.yaml").symlink_to(args.metadata)
    env.setdefault("NXF_HOME", str(work / "nextflow-home"))
    env.setdefault("NXF_OFFLINE", "true")
    if (nextflow.parent / "java/bin/java").is_file():
        env.setdefault("JAVA_HOME", str(nextflow.parent / "java"))
    if (nextflow.parent / "capsule").is_dir():
        env.setdefault("CAPSULE_CACHE_DIR", str(nextflow.parent / "capsule"))
    trace = work / "trace.tsv"
    checked([nextflow, "-log", work / "nextflow.log", "run", args.source / "main.nf", "-ansi-log", "false",
             "-with-trace", trace, "--harm", "--file", data, "--ref", ref, "--chromlist", args.chromosomes,
             "--threshold", str(args.threshold), "--terminate_error", "true", "--version", RELEASE], work, env, log)
    final = work / study / "final"
    for suffix in (".running.log", ".h.tsv.gz", ".h.tsv.gz.tbi", ".h.tsv.gz-meta.yaml"):
        file = final / (study + suffix)
        if not file.is_file() or not file.stat().st_size:
            raise ValueError("Nextflow did not publish " + file.name + ". Inspect input mapping and original QC requirements")
        shutil.copyfile(file, args.out / file.name)
    report = (final / (study + ".running.log")).read_text()
    result = re.search(r"(?m)^Result\s+([^\s]+)", report)
    if not result or result[1] != "SUCCESS_HARMONIZATION":
        raise ValueError("Original workflow QC result: " + (result[1] if result else "absent") + ". Inspect the supplied reference and summary statistics")
    with trace.open() as stream:
        tasks = list(csv.DictReader(stream, delimiter="\t"))
    if not tasks or any(t["status"] not in {"COMPLETED", "CACHED"} for t in tasks):
        raise ValueError("The original workflow trace contains incomplete tasks")
    shutil.copyfile(trace, args.out / "trace.tsv")
    failures = re.search(r"\((\s*\d+) of \d+ \) sites failed to harmonise", report)
    if failures and int(failures[1]):
        warnings.append("Original workflow reported unresolved variants. Review the failed harmonisation section of " + study + ".running.log.")
    return {"chromosomes": chromosomes, "qc": result[1], "tasks": len(tasks), "output_assembly": "GRCh38"}, inputs_before


def fingerprints(inputs):
    return {key: digest(path) for key, path in inputs.items()}


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--stage", choices=("aligned", "workflow"), required=True)
    for name in ("source", "sumstats", "reference", "out"):
        parser.add_argument("--" + name, type=lambda value: Path(value).absolute(), required=True)
    parser.add_argument("--metadata", type=lambda value: Path(value).absolute())
    parser.add_argument("--nextflow", default="nextflow")
    parser.add_argument("--chromosomes", default=",".join(CHROMOSOMES))
    parser.add_argument("--threshold", type=float, default=.99)
    parser.add_argument("--palin-mode", choices=("consensus","forward","reverse","drop","infer"), default="consensus")
    parser.add_argument("--af-vcf-field", "--af-field", default="AF_NFE")
    parser.add_argument("--infer-maf-threshold", type=float, default=.42)
    args = parser.parse_args()
    if not 0 <= args.threshold <= 1 or not 0 <= args.infer_maf_threshold <= .5:
        raise ValueError("Use a consensus threshold in [0,1] and inference MAF in [0,0.5]")
    if args.stage == "workflow" and args.metadata is None:
        raise ValueError("Provide --metadata for the full workflow")
    source_digest(args.source)
    versions = {"python": sys.version.split()[0]}
    for package in ("pandas", "pysam", "gwas-sumstats-tools", "pyyaml") + (("duckdb", "pyliftover", "pyarrow") if args.stage == "workflow" else ()):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError as exc:
            raise Missing("Install the original Python dependencies with install_original.sh. Missing " + package) from exc
    inputs = {"sumstats": require(args.sumstats)}
    warnings = []
    env = os.environ.copy()
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    # The original Nextflow tasks interpolate work paths in shell commands.
    scratch_parent = args.out
    if args.stage == "workflow" and os.name == "posix" and not re.fullmatch(r"[/A-Za-z0-9._-]+", str(args.out)):
        scratch_parent = Path("/tmp")
    with tempfile.TemporaryDirectory(prefix="original-", dir=scratch_parent) as scratch:
        work = Path(scratch)
        runner = aligned if args.stage == "aligned" else workflow
        details, before = runner(args, work, env, args.out / "upstream.log", warnings, inputs)
        if before != fingerprints(inputs):
            raise ValueError("A study or reference file changed during execution")
        source_digest(args.source)
    details.update(stage=args.stage, release=RELEASE, source_commit=REVISION, source_digest=SOURCE_SHA256,
                   input_sha256=before, versions=versions, threshold=args.threshold)
    (args.out / "runtime.json").write_text(json.dumps(details, indent=2, sort_keys=True) + "\n")
    (args.out / "upstream-warnings.txt").write_text("".join(w + "\n" for w in warnings))


if __name__ == "__main__":
    try:
        main()
    except Missing as ex:
        print(str(ex), file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError) as ex:
        print(str(ex), file=sys.stderr)
        sys.exit(2)
