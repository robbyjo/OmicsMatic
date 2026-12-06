#!/usr/bin/env python3
"""Run selected unmodified GWAS_E2G_benchmarking v1.0 Snakemake targets on public inputs."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

RELEASE = "c43bee694c6abfa1cf54477fc433ba8e370ded18"
PREDICTIONS_SHA = "7bc0912799211882bd8db85586c6ce8846c30cdd14543256eb53f4a562ea2d24"
CHR22_BIM_SHA = "27a0a5f1205a97e7b25259aa02855c4e32dc1d36d1a1b5a3bd3e4b2a759df81a"
BIOSAMPLE = "PBMC_17_B"
METHOD = "scE2G_multiome"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path, rows):
    with path.open("x", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def plan(a):
    for path, expected in [(a.predictions, PREDICTIONS_SHA), (a.chr22_bim, CHR22_BIM_SHA)]:
        if sha(path) != expected:
            raise ValueError(f"Unexpected reference identity for {path}")
    run = a.out
    run.mkdir(parents=True, exist_ok=False)
    (run / "workflow").symlink_to(a.upstream / "workflow", target_is_directory=True)
    ann = a.upstream / "resources/genome_annotation"
    partition = ann / "PartitionCombined.bed"
    with (run / "chr22.control.background.bed").open("x") as dest, a.chr22_bim.open() as src:
        for line in src:
            chrom, rsid, _, bp, _, _ = line.split()
            if chrom != "22" or int(bp) <= 0:
                raise ValueError(f"Unexpected chromosome or position in {a.chr22_bim}")
            dest.write(f"chr22\t{int(bp)-1}\t{bp}\t{rsid}\n")
    full_map = a.predictions
    if a.case == "chromosome22":
        full_map = run / "PBMC_17_B.chr22.tsv.gz"
        with gzip.open(a.predictions, "rb") as src, gzip.open(full_map, "xb", compresslevel=2) as dest:
            dest.write(next(src))
            for line in src:
                if line.startswith(b"chr22\t"):
                    dest.write(line)
    table(run / "predictions.tsv", [["biosample", METHOD], [BIOSAMPLE, full_map]])
    table(run / "methods.tsv", [
        ["method", "boolean", "inverse_predictor", "pred_name_long", "threshold", "score_col", "color"],
        [METHOD, "FALSE", "FALSE", "scE2G (Multiome)", "0.177", "E2G.Score.qnorm", "#792374"]])
    table(run / "comparisons.tsv", [["name", "biosample", "trait"],
                                    ["Bcell_Lym", BIOSAMPLE, "Lym"]])
    variant_files = [["trait", "variant_file"]]
    with (a.upstream / "resources/UKBB_variant_key.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["trait"]
            variant = a.upstream / row["variant_file"]
            if a.case == "chromosome22":
                target = run / (name + ".chr22.tsv")
                with variant.open() as src, target.open("x") as dest:
                    header = next(src)
                    chrom_idx = header.strip().split("\t").index("chr")
                    dest.write(header)
                    for line in src:
                        if line.split("\t")[chrom_idx] == "chr22":
                            dest.write(line)
                variant = target
            variant_files.append([name, variant])
    table(run / "traits.tsv", variant_files)
    config = dict(results="results", methodsTable=str(run / "methods.tsv"),
                  predictionsTable=str(run / "predictions.tsv"), methods=[METHOD],
                  comparisonsTable=str(run / "comparisons.tsv"), biosampleGroups={}, traitGroups={},
                  baseDir=str(run), scratchDir=str(run / "tmp"), nThresholdSteps=25,
                  thresholdPIP=0.1, thresholdPval=0.05, numPoPSGenes=2, numPredGenes=2,
                  plotFixedScale=False, variantKey=str(run / "traits.tsv"),
                  genePrioritizationTable=str(a.upstream / "resources/UKBiobank.ABCGene.anyabc.tsv"),
                  bgVariants=str(run / "chr22.control.background.bed"),
                  chrSizes=str(ann / "GRCh38_main.chrom.sizes.tsv"), partition=str(partition),
                  TSS=str(ann / "CollapsedGeneBound.hg38.intGENCODEv43.TSS500bp.bed"))
    (run / "config.json").write_text(json.dumps(config, indent=2) + "\n")
    if a.case == "genome-linking":
        targets = ["baseline/gene_linking/precisionRecall.byTrait.tsv.gz",
                   f"{METHOD}/gene_linking/precisionRecall.traitByBiosample.tsv.gz"]
    else:
        targets = [f"{METHOD}/variant_overlap/enrichmentRecall.thresholded.traitByBiosample.tsv.gz",
                   f"{METHOD}/variant_overlap/enrichmentRecallAcrossThresholds.forBiosample{BIOSAMPLE}.tsv.gz"]
    (run / "targets.json").write_text(json.dumps(targets, indent=2) + "\n")


def execute(a):
    targets = json.loads((a.out / "targets.json").read_bytes())
    log = a.out / ("snakemake-" + str(a.attempt) + ".log")
    child = {**os.environ, "PATH": str(a.runtime / "bin") + os.pathsep + os.environ["PATH"],
             "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "POLARS_MAX_THREADS": "4"}
    cmd = [str(a.runtime / "engine/bin/python"), "-m", "snakemake", "--snakefile",
           str(a.upstream / "workflow/Snakefile"), "--cores", str(a.cores), "--keep-incomplete",
           "--notemp", "--rerun-incomplete", "--printshellcmds", "--configfile", str(a.out / "config.json"),
           "--", *(str(a.out / "results" / target) for target in targets)]
    with log.open("x") as f:
        status = subprocess.run(cmd, cwd=a.out, env=child, stdout=f, stderr=subprocess.STDOUT)
    with (a.out / f"original-execution-{a.attempt}.json").open("x") as dest:
        json.dump({"original_exit":status.returncode,"log_sha256":sha(log)},dest,indent=2)
        dest.write("\n")
    if status.returncode:
        raise RuntimeError(f"Original workflow exited {status.returncode}. Inspect {log} and its rule log before retrying with a new --attempt.")
    for target in targets:
        p = a.out / "results" / target
        with gzip.open(p, "rt") as stream:
            if sum(1 for _ in stream) <= 1:
                raise ValueError(f"Original workflow produced no data rows for {p}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, choices=["genome-linking", "chromosome22"])
    for name in ("upstream", "predictions", "chr22-bim", "runtime", "out"):
        parser.add_argument("--" + name, type=lambda p: Path(p).absolute(), required=True)
    parser.add_argument("--cores", type=int, default=4)
    parser.add_argument("--attempt", type=int, default=1)
    parser.add_argument("--retry", action="store_true")
    a = parser.parse_args()
    try:
        if not a.retry:
            plan(a)
        execute(a)
    except (OSError, ValueError, RuntimeError) as exc:
        skip = isinstance(exc, (FileNotFoundError, PermissionError))
        print(("SKIP3: " if skip else "FAIL2: ") + str(exc), file=sys.stderr)
        sys.exit(3 if skip else 2)
