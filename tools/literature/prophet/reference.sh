#!/usr/bin/env bash
# Replay on restored files in a fresh working directory, using Java 21 and Philosopher 4.2.2.
set -euo pipefail
: "${PHILOSOPHER:?Set PHILOSOPHER to the validated executable}"
: "${OMICS_JAR:?Set OMICS_JAR to the packaged JAR}"
p=$(realpath "$PHILOSOPHER")
jar=$(realpath "$OMICS_JAR")
db=$(realpath reconstructed-target-decoy.fasta)
qualifier=$(realpath "$(dirname "$0")/qualify.py")
for path in direct direct-repeat mini packaged runs.tsv; do
    if [[ -e "$path" ]]; then echo "Use a fresh working directory; found $path" >&2; exit 2; fi
done
mkdir -p direct mini/direct
printf 'pepxml\nC_1.pepXML\nC_2.pepXML\n' > runs.tsv
printf 'pepxml\ndirect/run1.pepXML\ndirect/run2.pepXML\n' > mini/list.tsv
for i in 1 2; do
    cp "C_${i}.pepXML" "direct/run${i}.pepXML"
    awk '/<spectrum_query /{n++; skip=(n%10!=1)} {if (!skip) print} /<\/spectrum_query>/{skip=0}' \
        "C_${i}.pepXML" > "mini/direct/run${i}.pepXML"
done
setup() {
    mkdir scratch
    "$p" workspace --init --nocheck --analytics=false --temp "$PWD/scratch"
    "$p" database --annotate "$db"
}
model() {
    "$p" peptideprophet "$@" --database "$db" --decoy rev_ --decoyprobs --ppm --accmass --nonparam --expectscore run1.pepXML run2.pepXML
}
report() {
    local peptides=$1
    shift
    "$p" filter --pepxml "$peptides" --tag rev_ --psm 0.01 --pep 0.01 --ion 0.01 "$@"
    "$p" report
    test -s psm.tsv
}
(
    cd direct
    setup
    model
    "$p" proteinprophet --maxppmdiff 2000000 --output proteins interact-run1.pep.xml interact-run2.pep.xml
    test -s proteins.prot.xml
    mkdir validated
    mv interact-run1.pep.xml interact-run2.pep.xml validated/
    report validated --protxml proteins.prot.xml --prot 0.01 --sequential --razor
)
(
    cd mini/direct
    setup
    model --combine
    mkdir validated
    mv interact.pep.xml validated/
    report validated
)
mkdir direct-repeat mini/repeat
(cd direct-repeat; setup; report ../direct/validated --protxml ../direct/proteins.prot.xml --prot 0.01 --sequential --razor)
(cd mini/repeat; setup; report ../direct/validated)
java -jar "$jar" prophet --mode protein --pool separate --inputs runs.tsv --database "$db" \
    --philosopher "$p" --sequential true --razor true --out packaged
java -jar "$jar" prophet --mode peptide --pool combined --inputs mini/list.tsv --database "$db" \
    --philosopher "$p" --out mini/packaged
python3 -B "$qualifier" .
