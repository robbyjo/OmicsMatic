#!/usr/bin/env bash
# Restore the GCS inputs into the current directory. An academic installation is required.
set -euo pipefail
umask 077
dest=$1
mkdir "$dest"
run() {
    local name=$1
    shift
    java -jar chimerax.jar chimerax "$@" --width 800 --height 600 --out "$dest/$name"
}
run primary --method scene --structure 9EA7.cif.gz --map emd_47801.map.gz --level 0.182
run alternative --method scene --structure 9EAG.cif.gz --map emd_47801_additional_1.map.gz
run focused --method scene --structure 9E9R.cif.gz --map emd_47801_additional_2.map.gz
run model-only --method scene --structure 9EA7.cif.gz
run domains --method domains --structure mttp.pdb --pae mttp-pae.json
run domains-custom --method domains --structure mttp.pdb --pae mttp-pae.json --cutoff 3 --resolution 1 --min-size 20
