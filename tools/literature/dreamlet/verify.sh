#!/usr/bin/env bash
# Run from a fresh directory containing the ten restored inputs listed in REFERENCE-GCS.json.
set -euo pipefail
test "$#" -eq 1 || { echo "Usage: bash verify.sh /absolute/path/to/omicsmatic.jar" >&2; exit 2; }
jar=$(realpath "$1")
scripts=$(cd "$(dirname "$0")" && pwd)
prefix=${DREAMLET_PREFIX:-"$HOME/.local/opt/omicsmatic/dreamlet"}
shared=${DREAMLET_SHARED_LIBS:-"$prefix/common:$HOME/.local/opt/omicsmatic/variancepartition/1.33.11:$HOME/.cache/omicsmatic/azimuth051-20261202/library"}
export LD_LIBRARY_PATH="$prefix/gsl-ubuntu/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
r() { Rscript --vanilla "$scripts/qualify.R" "$@"; }
use_version() {
    version="$1"
    local additional=""
    if [[ "$version" == 1.4.1 ]]; then additional="$prefix/bioc320:"; fi
    export R_LIBS_USER="$prefix/$version:${additional}$shared"
}
run() { java -jar "$jar" dreamlet --version "$version" --r-library "$prefix/$version" "$@"; }
for d in crohn-subset crohn-paired native-input native-output; do test ! -e "$d"; done
tar -xzf crohn-subset.tar.gz
tar -xzf crohn-paired.tar.gz
use_version 1.4.1
r prepare-rna
r prepare-peaks
r prepare-paired
python3 -B "$scripts/meta_reference.py"
java -jar "$jar" single-cell --method pseudobulk --cells native-input/cells.tsv --samples native-input/samples.tsv \
    --features native-input/features.tsv --counts native-input/counts.tsv --min-cells 1 --min-counts 0 --min-features 0 --out native-output
java -jar "$jar" dreamlet --method meta --input meta-input.tsv --out meta-native
run --method aggregate --input rna.rds --out agg-rna
r direct rna.rds direct-rna aggregate
r compare-aggregate agg-rna direct-rna
r compare-native direct-rna
run --method model --input rna.rds --formula '~ group_id' --coefficient group_idstim \
    --min-cells 5 --min-count 1 --min-samples 3 --min-prop 0 --out model-rna
r direct rna.rds direct-model-rna model
r compare-model model-rna direct-model-rna model
use_version 0.99.6
run --method aggregate --input peaks.rds --out agg-peaks
r direct peaks.rds direct-peaks aggregate
r compare-aggregate agg-peaks direct-peaks
filters=(--min-cells 3 --min-count 1 --min-samples 6 --min-prop 0)
run --method model --input paired.rds --formula '~ inflammation_status + (1|patient)' \
    --coefficient inflammation_statusadjInf "${filters[@]}" --out model-peaks
r direct paired.rds direct-model-peaks model
r compare-model model-peaks direct-model-peaks model
use_version 1.1.17
run --method fractions --input paired.rds --formula '~ is_adjacent + (1|patient)' "${filters[@]}" --out fractions-peaks
r direct paired.rds direct-fractions fractions
r compare-model fractions-peaks direct-fractions fractions
r direct-meta meta-input.tsv direct-meta.tsv
Rscript --vanilla -e 'a=read.delim("meta-native/results/meta.tsv",check.names=FALSE); b=read.delim("direct-meta.tsv",check.names=FALSE); a=a[order(a$ID,a$assay),];b=b[order(b$ID,b$assay),];rownames(a)=rownames(b)=NULL;stopifnot(nrow(a)==320, isTRUE(all.equal(a,b,tolerance=1e-12)))'
