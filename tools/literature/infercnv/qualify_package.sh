#!/usr/bin/env bash
# Usage: bash qualify_package.sh Rscript CLI.jar edition i6|continuous|all-cells mtx|tsv NEW_DIRECTORY
set -eu
umask 077
r=$(realpath "$1")
jar=$(realpath "$2")
version=$3
profile=$4
format=$5
script=$(realpath "$(dirname "$0")/package_control.R")
mkdir "$6"
cd "$6"
"$r" --vanilla "$script" prepare "$PWD" >prepare.log 2>&1
"$r" --vanilla "$script" direct "$PWD" "$profile" "$format" >direct.log 2>&1
flags=(--counts "counts.$format" --format "$format" --annotations annotations.tsv --gene-order gene-order.tsv
       --edition "$version" --rscript "$r" --no-plot true
       --analysis-mode samples --threads 1 --seed 3241 --export-expression true --out packaged)
case "$format" in
    mtx) flags+=(--features features.txt --cells cells.txt) ;;
    tsv) ;;
    *) exit 2 ;;
esac
case "$profile" in
    i6) flags+=(--hmm true --hmm-type i6 --denoise true --cluster-by-groups true --bayes-max-p-normal 0) ;;
    continuous) ;;
    all-cells) flags+=(--all-cells-reference true --scipen 100) ;;
    *) exit 2 ;;
esac
if [[ "$profile" != "all-cells" ]]; then flags+=(--reference-groups reference-groups.txt); fi
java -jar "$jar" infercnv "${flags[@]}" >packaged.log 2>&1
"$r" --vanilla "$script" compare "$PWD" "$profile" "$format" >compare.log 2>&1
cat comparison.json
