#!/usr/bin/env bash
# Replay both public qualifications with the packaged CLI on the authorized Linux host.
set -euo pipefail
umask 077
work="${1:?Path to prepared qualification inputs}"
cd "$work"
java=("${JAVA:-java}" -XX:ActiveProcessorCount=1 -Xmx768m -jar tangram.jar tangram)
py="${TANGRAM_PYTHON:-$HOME/.local/opt/omicsmatic/tangram/1.0.3/bin/python}"
"${java[@]}" --reference public/test_ad_sc.h5ad --spatial public/test_ad_sp.h5ad --prepared true \
  --mode clusters --annotation subclass_label --device cpu --epochs 500 --seed 42 \
  --density-prior rna_count_based --lambda-d 1 --project-genes true --python "$py" --out packaged-clusters
"${java[@]}" --reference cell-control/reference.h5ad --spatial cell-control/spatial.h5ad --markers cell-control/markers.txt \
  --mode cells --annotation subclass_label --device cpu --epochs 50 --seed 42 --density-prior uniform \
  --project-genes true --python "$py" --out packaged-cells
"$py" -B qualify.py "$PWD" --out ORIGINAL-VS-PACKAGED.json
