#!/usr/bin/env bash
# Recreate the complete C01939A4 study comparison in a fresh directory.
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo "Usage: $0 ORIGINAL_H5AD OMICSMATIC_JAR COMMOT_PYTHON NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
source_file=$(realpath "$1")
jar=$(realpath "$2")
# Keep the venv path so the interpreter sees its private packages.
python=$(realpath -s "$3")
scripts=$(cd "$(dirname "$0")" && pwd)
mkdir "$4"
cd "$4"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0
"$python" -B "$scripts/prepare_face_section.py" --source "$source_file" --out prepared
"$python" -B "$scripts/reference_face_section.py" --input prepared/C01939A4-spatial.h5ad --out direct-full
java -Xmx2g -jar "$jar" commot --input prepared/C01939A4-spatial.h5ad --python "$python" \
    --distance 500 --min-cell-pct 0.05 --database-name cellchat --out packaged-full
"$python" -B "$scripts/verify_spatial.py" verify --upstream-result direct-full/augmented.h5ad \
    --upstream-pairs direct-full/filtered-pairs.tsv --input prepared/C01939A4-spatial.h5ad --distance 500 \
    --spatial-key spatial --results packaged-full/results --report FULL-SECTION.json
