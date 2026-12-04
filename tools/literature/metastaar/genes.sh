#!/usr/bin/env bash
set -euo pipefail
D=$(realpath "${1:?directory with gene-sources.json and downloaded VCF subsets}")
J=$(realpath "${2:?packaged jar}"); P=$(realpath "${3:?private R prefix}")
here=$(cd "$(dirname "$0")" && pwd)
cd "$D"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript --vanilla "$here/gene_inputs.R" "$D"
for gene in MSH6 TTN GNAS; do
    read -r chr start end < <(python3 -c 'import json,sys; r=json.load(open("gene-sources.json"))[sys.argv[1]]; print(r["chr"],r["cds_start"],r["cds_end"])' "$gene")
    base=(--method worker --gds "$D/$gene.gds" --build GRCh37 --chr "$chr" --start "$start" --end "$end" --r-library "$P/library")
    if [[ "$gene" == GNAS ]]; then
        java -jar "$J" metastaar "${base[@]}" --study C --trait NULL127 --family gaussian --samples "$D/null127.tsv" --out "$D/GNAS-worker"
        continue
    fi
    printf 'results\n' > "$gene-cohorts.tsv"
    pids=()
    for i in 1 2 3; do
        out="$gene-C$i"
        java -jar "$J" metastaar "${base[@]}" --study "C$i" --trait B106 --family binomial --samples "$D/C$i.tsv" \
             --covariates x --cov-maf 0.01 --out "$D/$out" > "$out.log" 2>&1 &
        pids+=($!)
        printf '%s/results\n' "$out" >> "$gene-cohorts.tsv"
    done
    for proc in "${pids[@]}"; do wait "$proc"; done
    java -jar "$J" metastaar --method meta --cohorts "$D/$gene-cohorts.tsv" --sets "$D/$gene-set.tsv" \
          --rare-maf 0.001 --r-library "$P/library" --out "$D/$gene-meta"
done
