#!/bin/sh
set -eu
: "${TRADESEQ_MODERN:?Set TRADESEQ_MODERN to the R 4.3 tradeSeq 1.16.0 prefix}"
invoke() {
    java -jar omicsmatic-0.4.1.jar tradeseq --matrix receiver/counts.mtx --features receiver/genes.txt \
         --barcodes receiver/cells.txt --pseudotime receiver/time.tsv "$@"
}
expect() {
    label=$1; expected=$2; shift 2
    code=0; invoke "$@" --out "$label" || code=$?
    test "$code" -eq "$expected" && test -s "$label/WARNINGS.md" && test ! -e "$label/results" || exit 1
    printf '%s\t%d\n' "$label" "$code" >> control-codes.tsv
}
test ! -e control-codes.tsv
printf 'case\texit\n' > control-codes.tsv
expect missing-runtime 3 --profile trajectory --weights receiver/weights.tsv --rscript ./missing-Rscript
expect wrong-edition 3 --profile commot-receiver --weights receiver/weights.tsv --rscript "$TRADESEQ_MODERN/bin/Rscript"
awk 'NR!=2' receiver/weights.tsv > weights-missing-cell.tsv
expect missing-cell 2 --profile fallopian-axis --weights weights-missing-cell.tsv --rscript "$TRADESEQ_MODERN/bin/Rscript"
