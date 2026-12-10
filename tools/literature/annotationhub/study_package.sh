#!/usr/bin/env bash
# Tested version-specific projection plus all source count matrices and two normalized sensitivity matrices.
set -euo pipefail
if [[ $# != 5 ]]; then echo "usage: study_package.sh JAR ENSDB REFERENCE_DIR ORIGINAL_R_REFERENCE NEW_OUTPUT" >&2; exit 2; fi
jar=$(realpath "$1"); db=$(realpath "$2"); refs=$(realpath "$3"); direct=$(realpath "$4")
mkdir "$5"; dst=$(realpath "$5")
run=(java -Xmx3g -jar "$jar")
"${run[@]}" annotationhub tx2gene --ensdb "$db" --out "$dst/map" > "$dst/map.log" 2>&1
cmp "$dst/map/author-tx2gene.tsv" "$direct/literal-map.tsv"
# Both importers strip quantification IDs. Their sensitivity map must already contain stable IDs.
awk 'BEGIN {FS=OFS="\t"} NR>1 {sub(/\..*$/,"",$1)} {print $1,$2}' "$dst/map/tx2gene.tsv" > "$dst/map/stable-tx2gene.tsv"
cmp "$dst/map/stable-tx2gene.tsv" "$direct/stable-map.tsv"
"${run[@]}" annotationhub tx2gene --ensdb "$db" --id-column tx_id --out "$dst/stable-map" > "$dst/stable-map.log" 2>&1
cmp "$dst/stable-map/tx2gene.tsv" "$direct/stable-map.tsv"
cmp "$dst/stable-map/tx2gene.tsv" "$dst/map/stable-tx2gene.tsv"
printf 'sample\tpath\n' > "$dst/samples.tsv"
for id in GSM6053295 GSM6053301 GSM6053305; do printf '%s\t%s\n' "$id" "$refs/$id.quant.sf.gz" >> "$dst/samples.tsv";done
for mode in gene-exact transcript-exact gene-length-exact gene-stable gene-length-stable;do
  method=no;policy=exact;level=gene
  [[ $mode != *-stable ]] || policy=strip-version
  [[ $mode != *-length-* ]] || method=lengthScaledTPM
  [[ $mode != transcript-exact ]] || level=transcript
  args=(transcript-import --samples "$dst/samples.tsv" --format salmon --level "$level" --counts-from-abundance "$method" --id-policy "$policy" --transcriptome-id "GSE201237-Ensembl96" --inferential-replicates drop --out "$dst/$mode")
  if [[ $level == gene ]];then
    map="$dst/map/tx2gene.tsv"
    [[ $policy != strip-version ]] || map="$dst/stable-map/tx2gene.tsv"
    args+=(--tx2gene "$map" --unmapped drop)
  fi
  "${run[@]}" "${args[@]}" > "$dst/$mode.log" 2>&1
done
