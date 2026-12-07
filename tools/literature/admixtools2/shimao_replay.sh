#!/usr/bin/env bash
# Rebuild the public human study comparison in a new private working directory.
set -euo pipefail
if [[ $# != 6 ]]; then
    echo "Usage: bash shimao_replay.sh OMIX_DIR WORKBOOK AADR_DIR JAR RSCRIPT NEW_WORK" >&2
    exit 2
fi
tools=$(cd "$(dirname "$0")" && pwd)
omix=$(realpath "$1")
workbook=$(realpath "$2")
aadr=$(realpath "$3")
jar=$(realpath "$4")
rscript=$(realpath "$5")
mkdir -m 700 "$6"
cd "$6"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
graphs=$(realpath "$tools/../../../docs/literature/admixtools2/shimao-topologies")
python3 "$tools/shimao_graph_input.py" --omix "$omix" --workbook "$workbook" --aadr "$aadr" --out graph-study
"$rscript" --vanilla "$tools/shimao_search.R" prepare graph-study/graph study-f2.rds
cli() {
    java -jar "$jar" admixtools2 "$@" --rscript "$rscript"
}
cli f2-original --geno-prefix graph-study/graph --populations graph-study/populations.txt \
    --blgsize 0.05 --maxmiss 0 --auto-only true --adjust-pseudohaploid true --out pack-f2
f2=$PWD/pack-f2/f2-blocks.rds
"$rscript" --vanilla "$tools/shimao_refit.R" study-f2.rds "$graphs" s9-qualified
panels=(S9a S9b S9c S9d)
for i in 0 1 2 3; do
    cli qpgraph-original --f2-rds "$f2" --graph "$graphs/${panels[i]}.tsv" \
        --seed "$((71901+i))" --numstart 10 --return-fstats true --out "pack-fit-$i"
done
printf 'phase\tmixtures\tdirect\tpackaged\n' > comparisons.tsv
for phase in free constrained; do
    last=8
    seed_base=71000
    bounds=()
    if [[ $phase == constrained ]]; then
        last=3
        seed_base=71100
        bounds=(--admix-constraints "$PWD/graph-study/deep-unadmixed.tsv")
    fi
    for ((i=0; i<=last; ++i)); do
        direct="study-$phase-$i"
        packaged="pack-$phase-$i"
        "$rscript" --vanilla "$tools/shimao_search.R" search study-f2.rds "$direct" "$phase" "$i"
        cli find-graphs-original --f2-rds "$f2" --numadmix "$i" --max-admix "$i" \
            --outpop Mbuti --stop-gen 100 --seed "$((seed_base+i))" "${bounds[@]}" --out "$packaged"
        printf '%s\t%d\t%s\t%s\n' "$phase" "$i" "$direct" "$packaged" >> comparisons.tsv
    done
done
"$rscript" --vanilla "$tools/shimao_compare.R" "$PWD" comparisons.tsv s9-qualified "$jar" SHIMAO-COMPARISON.json
