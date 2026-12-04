#!/usr/bin/env bash
# Compare distance choices for the published RSPO3/LGR6 counts in the two liver biopsies.
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo "Usage: $0 PREPARED_INPUTS OMICSMATIC_JAR COMMOT_PYTHON NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
inputs=$(realpath "$1")
jar=$(realpath "$2")
python=$(realpath -s "$3")
scripts=$(cd "$(dirname "$0")" && pwd)
mkdir "$4"
cd "$4"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0
for sample in MASH-3096 MASH-9136; do
    for radius in 1.25 2.25; do
        output="$sample-radius-$radius"
        java -Xmx1g -jar "$jar" commot --input "$inputs/$sample.h5ad" --ligrec "$inputs/pair.tsv" \
            --database-name liver-map --min-cell-pct 0 --distance "$radius" --python "$python" --out "$output"
        "$python" -B "$scripts/verify_spatial.py" verify --input "$inputs/$sample.h5ad" --lr-table "$inputs/pair.tsv" \
            --database-name liver-map --min-cell-pct 0 --distance "$radius" --results "$output/results" --report "$output-comparison.json"
    done
done
