#!/bin/sh
# Run from the restored four-array directory on Linux. The JAR must already be built.
set -eu
: "${JAR:?Set JAR to the absolute path of the built OmicsMatic executable jar}"
: "${R_LIBS_USER:?Set R_LIBS_USER to the tested private R package directory}"
tools=$(CDPATH='' cd "$(dirname "$0")" && pwd)
for item in original cn-reference.rds samples.tsv controls.tsv fit detection QUALIFICATION.json; do
    if test -e "$item"; then echo "Use a fresh qualification directory. Existing $item" >&2; exit 2; fi
done
Rscript --vanilla "$tools/direct.R"
Rscript --vanilla "$tools/direct-cn.R"
printf 'sample\tprefix\n' > samples.tsv
for green in GSM*_Grn.idat.gz; do
    printf '%s\t%s\n' "${green%%_*}" "${green%_Grn.idat.gz}" >> samples.tsv
done
printf 'target\tcontrol\nGSM8471743\tGSM8471623\nGSM8471743\tGSM8472063\n' > pairs.tsv
run() { java -jar "$JAR" sesame-array "$@"; }
run --samples samples.tsv --annotations . --r-library "$R_LIBS_USER" --cnv-controls pairs.tsv --qc-success nonmissing --out fit
run --qc-table fit/results/qc.tsv --qc-success detection --out detection
expect() {
    label=$1; expected=$2; shift 2
    code=0; run "$@" --out "$label" || code=$?
    test "$code" -eq "$expected" && test -s "$label/WARNINGS.md" && test ! -e "$label/results" || exit 1
    printf '%s\t%d\n' "$label" "$code" >> controls.tsv
}
printf 'case\texit\n' > controls.tsv
expect missing_reference_exit 3 --samples samples.tsv --annotations missing
expect missing_rscript_exit 3 --samples samples.tsv --annotations . --rscript ./missing-rscript
R_LIBS_USER=/nonexistent expect wrong_package_exit 3 --samples samples.tsv --annotations .
printf 'sample\tprefix\nunknown\tnot-an-idat\n' > invalid.tsv
expect bad_sheet_exit 2 --samples invalid.tsv --annotations .
Rscript --vanilla "$tools/compare.R" fit/results QUALIFICATION.json
