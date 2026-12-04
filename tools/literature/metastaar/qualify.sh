#!/usr/bin/env bash
set -euo pipefail
D=$(realpath "${1:?qualification directory}")
J=$(realpath "${2:?packaged jar}")
P=$(realpath "${3:?MetaSTAAR prefix}")
cd "$D"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
gds=$(cat gds-path.txt)
worker() {
    local method=$1 cohort=$2 trait=$3 fam=$4 name=$5
    shift 5
    java -Xmx1g -jar "$J" metastaar --method worker --gds "$gds" --samples "$D/$method$cohort.tsv" \
       --study "C$cohort" --trait "$trait" --family "$fam" --build GRCh37 --chr 22 --start 20000000 --end 20800000 \
       --covariates x --r-library "$P/library" --out "$D/$name" "$@"
}
for contrast in quant binary; do
    if [[ "$contrast" == quant ]]; then trait=Q; fam=gaussian; else trait=B; fam=binomial; fi
    printf 'results\n' > "cohorts-$contrast.tsv"
    pids=()
    for cohort in 1 2 3; do
        name="worker-$contrast-$cohort"
        printf '%s/results\n' "$name" >> "cohorts-$contrast.tsv"
        worker "$contrast" "$cohort" "$trait" "$fam" "$name" > "$name.log" 2>&1 &
        pids+=($!)
    done
    for proc in "${pids[@]}"; do wait "$proc"; done
    java -jar "$J" metastaar --method meta --cohorts "$D/cohorts-$contrast.tsv" --sets "$D/sets.tsv" \
       --out "$D/meta-$contrast" --r-library "$P/library"
done
worker related 1 Q gaussian worker-related --kinship "$D/kinship.mtx" --kinship-ids "$D/kinship-ids.txt"
java -jar "$J" metastaar --method meta --cohorts "$D/cohorts-quant.tsv" --sets "$D/unannotated.tsv" \
    --out "$D/meta-unannotated" --r-library "$P/library"
