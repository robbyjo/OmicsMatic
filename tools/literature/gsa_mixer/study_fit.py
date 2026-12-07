"""Fit the original 2.1.1 models on P131 regional, released factor statistics."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time


def run(args, log):
    start = time.monotonic()
    with log.open("w") as out:
        process = subprocess.run([str(x) for x in args], stdout=out, stderr=subprocess.STDOUT, check=False)
    if process.returncode:
        raise RuntimeError(f"{log.name} exited {process.returncode}: {log.read_text()[-1200:]}")
    return {"arguments": [str(x) for x in args], "seconds": time.monotonic() - start, "exit": process.returncode}


def fit(args):
    os.environ.update({"OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_NUM_THREADS": str(args.threads)})
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    cmd = [args.runtime / "bin/python", args.runtime / "precimed/mixer.py"]
    reference = args.reference.resolve()
    stages = {}
    if args.stage == "base":
        # Supply exact released European GWAS allele and Z plus the documented
        # pre-heterogeneity N estimate. Conversion to MiXeR's five-column
        # regional files is delegated to its own split_sumstats command.
        stages["split"] = run(cmd + ["split_sumstats", "--trait1-file", args.trait,
                                     "--chr2use", "21-22", "--out", out / "trait.chr@.sumstats.gz"], out / "split.stdout")
    common = ["--lib", args.runtime / "lib/libbgmg.so", "--chr2use", "21-22",
              "--trait1-file", out / "trait.chr@.sumstats.gz",
              "--bim-file", reference / "refs/ldsc/1000G.EUR.QC.@.bim",
              "--annot-file", reference / "refs/ldsc/baseline_v2.2_1000G.EUR.QC.@.annot.gz",
              "--loadlib-file", reference / "cohort-ld/1000G.EUR.QC.@.bin", "--use-complete-tag-indices",
              "--seed", "1000", "--exclude-ranges", "MHC", "--hardprune-r2", "0.6", "--threads", str(args.threads)]
    if args.stage == "base":
        flags = ["--gsa-base", "--go-file", reference / "refs/reference/gsa-mixer-baseline-annot_10mar2023.csv"]
    else:
        flags = ["--gsa-full", "--make-snps-file", "--go-file", args.gene_annotation,
                 "--go-file-test", args.test_annotation, "--load-params-file", out / "base.json"]
    stages[args.stage] = run(cmd + ["plsa"] + flags + common + ["--out", out / args.stage], out / (args.stage + ".stdout"))
    (out / (args.stage + ".stages.json")).write_text(json.dumps(stages, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runtime", type=Path, required=True)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--trait", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--stage", choices=["base", "full"], required=True)
    p.add_argument("--gene-annotation", type=Path)
    p.add_argument("--test-annotation", type=Path)
    p.add_argument("--threads", type=int, default=8)
    args = p.parse_args()
    if args.stage == "full" and (not args.gene_annotation or not args.test_annotation):
        p.error("full requires both regional gene and test annotations")
    fit(args)
