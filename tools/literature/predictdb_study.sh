#!/usr/bin/env bash
# Restore the public objects from REFERENCE-GCS.json into a fresh working directory first.
set -euo pipefail
umask 077
scripts=$(cd "$(dirname "$0")" && pwd)
jar=$(realpath "$1")
trainer=$(realpath "${2:-$HOME/.local/opt/omicsmatic/predictdb/54dad648/gtex_v7_nested_cv_elnet.R}")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B "$scripts/predictdb_paper_tables.py"
python3 -B "$scripts/predictdb_training_control.py"
mkdir -p direct/{run,summary,weights,covariances}
Rscript --vanilla - "$trainer" <<'RS'
source(commandArgs(trailingOnly=TRUE)[1])
root <- getwd()
genes <- read.delim("genes.tsv")
genes$start <- genes$tss
genes$end <- genes$tss
write.table(genes,"direct/genes.tsv",row.names=FALSE,quote=FALSE,sep="\t")
setwd("direct/run")
main(file.path(root,"variants.tsv"),file.path(root,"direct/genes.tsv"),file.path(root,"genotypes.tsv"),
     file.path(root,"expression.tsv"),file.path(root,"covariates.tsv"),18,"reference",seed=40612)
RS
java -jar "$jar" predictdb --method train-v7 --training-script "$trainer" --genes genes.tsv --variants variants.tsv \
    --genotypes genotypes.tsv --expression expression.tsv --covariates covariates.tsv --chromosome 18 --seed 40612 --out packaged-training
python3 -B "$scripts/predictdb_verify_training.py" . >training-comparison.json
python3 -B "$scripts/predictdb_brain_archive.py" .
for mode in within-ancestry deposited; do
    java -Xmx6g -jar "$jar" predictdb --method imputability --models all-models.tsv --fdr "$mode" --out "$mode"
done
Rscript --vanilla "$scripts/predictdb_verify_brain.R" .
