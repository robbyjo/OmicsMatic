#!/usr/bin/env bash
# Run from the directory containing study/, the built JAR and qualify.R. Libraries may be overridden.
set -euo pipefail
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
v=$1
cohort=$2
action=$3
out=$4
p="$HOME/.local/opt/omicsmatic"
export LD_LIBRARY_PATH="$p/dreamlet/gsl-ubuntu/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
common="$p/dreamlet/common:$HOME/.cache/omicsmatic/azimuth051-20261202/library"
case "$v" in
  0.99.6) libs="$p/crumblr/$v:$p/crumblr/common:$p/variancepartition/1.33.11:$common" ;;
  1.4.5) libs="$p/crumblr/$v:$p/crumblr/common:$p/dreamlet/1.4.1:$p/dreamlet/bioc320:$p/variancepartition/1.33.11:$common" ;;
  *) exit 2 ;;
esac
export R_LIBS_USER="${CRUMBLR_R_LIBS:-$libs}"
case "$action" in
  binary) args=(--method transform --transform clr_2class) ;;
  custom) args=(--method transform --pseudocount 1 --tau 2)
          if [[ $v == 1.4.5 ]]; then args+=(--max-ratio 3 --quantile 0.25); fi ;;
  fit|trend)
        args=(--method model --samples "study/$cohort-metadata.tsv")
        if [[ $action == trend ]]; then
          args+=(--formula '~Sex + Source + scale(PMI)' --coefficient Sexmale --age-column Age)
        elif [[ $cohort == disorder ]]; then
          args+=(--formula '~scale(Age) + Sex + diagnosis' --coefficient diagnosisAD --reference diagnosis=CTRL)
        elif [[ $cohort == lifespan-development ]]; then
          args+=(--formula '~log2(Age+1) + Sex + scale(PMI)' --coefficient 'log2(Age + 1)')
        else
          args+=(--formula '~log2(Age+1) + Sex + scale(PMI) + Source' --coefficient 'log2(Age + 1)')
        fi ;;
  *) exit 2 ;;
esac
java -jar "${CRUMBLR_JAR:-crumblr.jar}" crumblr --version "$v" --counts "study/$cohort-counts.tsv" --out "$out" "${args[@]}"
Rscript --vanilla qualify.R "$v" "$cohort" "$action" "$out"
