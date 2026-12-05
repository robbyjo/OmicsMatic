#!/usr/bin/env bash
# Fit both implementations on one public facial section and record their numerical agreement.
set -euo pipefail
umask 077
if [[ $# -ne 5 ]]; then
    echo "Usage: bash face_compare.sh A1|B1 data-directory new-result-directory tangram.jar python" >&2
    exit 2
fi
section=$1
case "$section" in
    A1) spatial=Periocular_wk9.h5ad ;;
    B1) spatial=Anterior_wk11.h5ad ;;
    *) echo "Choose A1 or B1." >&2; exit 2 ;;
esac
data=$(realpath "$2")
result=$(realpath -m "$3")
jar=$(realpath "$4")
python=$(realpath -s "$5")
tools=$(cd "$(dirname "$0")" && pwd)
mkdir "$result"
trap 'rc=$?; echo "$rc" > "$result/exit-status"' EXIT
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONHASHSEED=42 PYTHONDONTWRITEBYTECODE=1

"$python" -B "$tools/face_prepare.py" "$section" "$data/RNA_embedding.h5ad" "$data/$spatial" "$result/prepared" > "$result/preparation.log" 2>&1
reference="$result/prepared/public-section-reference.h5ad"
"$python" -B "$tools/face_fit.py" direct "$reference" "$data/$spatial" "$result/direct" > "$result/direct.log" 2>&1
java -XX:ActiveProcessorCount=1 -Xmx512m -jar "$jar" tangram \
    --reference "$reference" --spatial "$data/$spatial" --mode clusters --annotation general_annotation \
    --rank-markers 100 --density-prior rna_count_based --scale true --lambda-d 1 \
    --epochs 500 --device cpu --threads 1 --seed 42 --python "$python" \
    --out "$result/packaged" > "$result/packaged.log" 2>&1
"$python" -B "$tools/face_fit.py" compare "$section" "$result/direct" "$result/packaged/results" "$result/AGGREGATE.json"
java -XX:ActiveProcessorCount=1 -Xmx1g -jar "$jar" tangram project-cell-annotations \
    --mapping "$result/direct/mapping.h5ad" --spatial "$data/$spatial" --annotation general_annotation \
    --out "$result/native-projection" > "$result/native-comparison.log" 2>&1
"$python" -B "$tools/compare_projection.py" --mapping "$result/direct/mapping.h5ad" --spatial "$data/$spatial" \
    --annotation general_annotation --scores "$result/native-projection/results/cell-type-scores.tsv" \
    --original-scores "$result/direct/cell-type-scores.tsv" --receipt "$result/NATIVE-PROJECTION.json"
