#!/usr/bin/env bash
# Recreate both transport and k=5 directions for the published liver RSPO3/LGR6 maps.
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
mkdir directions
for sample in MASH-3096 MASH-9136; do
    for radius in 1.25 2.25; do
        output="$sample-radius-$radius"
        java -Xmx1g -jar "$jar" commot --input "$inputs/$sample.h5ad" --ligrec "$inputs/pair.tsv" \
            --database-name liver-map --min-cell-pct 0 --distance "$radius" --python "$python" --out "$output"
        "$python" -B "$scripts/verify_spatial.py" verify --input "$inputs/$sample.h5ad" --lr-table "$inputs/pair.tsv" \
            --database-name liver-map --min-cell-pct 0 --distance "$radius" --results "$output/results" --report "$output-comparison.json"
        direction="directions/$output-directions-k5"
        augmented="$output/results/augmented.h5ad"
        selection=(--database-name liver-map --ligand RSPO3 --receptor LGR6 --k 5)
        java -Xmx1g -jar "$jar" commot-direction --input "$augmented" --python "$python" \
            "${selection[@]}" --out "$direction"
        "$python" -B "$scripts/verify_direction.py" verify --input "$augmented" "${selection[@]}" \
            --results "$direction/results" --report "$direction.json"
    done
done

"$python" -B - <<'PY'
import json
from pathlib import Path

reports = {}
for sample in ("MASH-3096", "MASH-9136"):
    for radius in ("1.25", "2.25"):
        key = f"{sample}-radius-{radius}"
        report = Path("directions", key + "-directions-k5.json")
        reports[key] = json.loads(report.read_text(encoding="utf8"))
with Path("LIVER-DIRECTIONS.json").open("x", encoding="utf8") as handle:
    handle.write(json.dumps(reports, indent=2) + "\n")
PY
