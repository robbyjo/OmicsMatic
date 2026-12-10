#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 5 ]]; then echo "usage: study_package.sh JAR R_LIBRARY PANELS NEW_RUN_DIR RSCRIPT" >&2; exit 2; fi
jar=$(realpath "$1"); lib=$(realpath "$2"); panels=$(realpath "$3"); dest=$4; rscript=$(realpath "$5")
mkdir "$dest"; dest=$(realpath "$dest"); export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for pair in nhanes:identity nhanes:logit published:identity; do
  panel=${pair%:*}; link=${pair#*:}; p="$panels/$panel"
  target="$dest/$panel-$link"; mkdir "$target"
  for route in native original; do
    args=(explain --model "$p/model.tsv" --link "$link")
    if [[ $route == original ]]; then
      args=(explain-original --model "$p/model.tsv" --link "$link" --r-library "$lib" --rscript "$rscript" --version 0.9.1)
    fi
    java -jar "$jar" kernelshap "${args[@]}" --data "$p/data.tsv" --background "$p/background.tsv" --seed 42 --out "$target/$route" > "$target/$route.log" 2>&1
    for grouping in features groups; do
      for strata in all strata; do
        sum_args=(--values "$target/$route/shap.tsv")
        if [[ $grouping == groups ]]; then sum_args+=(--feature-groups "$p/groups.tsv"); fi
        if [[ $strata == strata ]]; then sum_args+=(--strata "$p/strata.tsv"); fi
        java -jar "$jar" kernelshap summarize "${sum_args[@]}" --out "$target/$route-$grouping-$strata" > "$target/$route-$grouping-$strata.log" 2>&1
      done
    done
  done
  if [[ $panel == nhanes ]]; then
    type=link;if [[ $link == logit ]]; then type=response; fi
    java -jar "$jar" kernelshap explain-original --model-rds "$p/local-model.rds" --predict-type "$type" --lambda lambda.min --model-package glmnet --r-library "$lib" --rscript "$rscript" --version 0.9.1 --data "$p/data.tsv" --background "$p/background.tsv" --seed 42 --out "$target/rds" > "$target/rds.log" 2>&1
  fi
done
