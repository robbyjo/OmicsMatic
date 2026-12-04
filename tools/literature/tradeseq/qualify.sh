#!/bin/bash
# Run in a fresh directory with the qualification-inputs archive already extracted.
set -eu
: "${TRADESEQ_MODERN:?Set TRADESEQ_MODERN to the tradeSeq 1.16.0 Linux prefix}"
: "${TRADESEQ_LEGACY:?Set TRADESEQ_LEGACY to the tradeSeq 1.0.1 Linux prefix}"
scripts=$(CDPATH='' cd "$(dirname "$0")" && pwd)
for data in trajectory axis receiver two-genes; do
    case "$data" in
        trajectory) profile=trajectory ;;
        axis) profile=fallopian-axis ;;
        *) profile=commot-receiver ;;
    esac
    p=$TRADESEQ_MODERN
    opts=()
    if [[ $profile = commot-receiver ]]; then
        p=$TRADESEQ_LEGACY
        opts=(--r-library "$p/patched-library")
    fi
    java -jar omicsmatic-0.4.1.jar tradeseq --profile "$profile" --rscript "$p/bin/Rscript" "${opts[@]}" \
        --matrix "$data/counts.mtx" --features "$data/genes.txt" --barcodes "$data/cells.txt" \
        --pseudotime "$data/time.tsv" --weights "$data/weights.tsv" --out "fit-$data"
    if [[ $data = two-genes ]]; then
        test ! -e fit-two-genes/results/scaled-smoothers.tsv
        grep -q 'at most two selected genes' fit-two-genes/WARNINGS.md
    else
        if [[ ! -d direct-$data ]]; then
            R_LIBS_USER="${opts[1]:-}" "$p/bin/Rscript" --vanilla "$scripts/direct.R" "$data" "$profile" "direct-$data"
        fi
        "$TRADESEQ_MODERN/bin/Rscript" --vanilla "$scripts/compare.R" "direct-$data" "fit-$data/results" "comparison-$data.tsv"
    fi
done
sh "$scripts/check-controls.sh"
python3 "$scripts/check-paper.py"
