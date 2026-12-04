#!/usr/bin/env bash
# Run against the two study workbooks and extracted, date-pinned source in a fresh fixture directory.
set -euo pipefail
D=$(realpath "${1:?fixture directory containing upstream, both dated prior files, p090.xlsx and p169.xlsx}")
JAR=$(realpath "${2:?packaged OmicsMatic jar}")
P=$(realpath "${3:?private PolyFun conda prefix}")
HERE=$(cd "$(dirname "$0")" && pwd)
S="$D/upstream"
E="$S/example_data"
export PATH="$P/bin:$PATH" R_HOME="$P/lib/R" R_LIBS_USER="$P/paper-library"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$D"
mkdir direct
/usr/bin/python3 "$HERE/study_tables.py" "$D"
if [[ "$JAR" != "$D/omicsmatic.jar" ]]; then cp --no-clobber "$JAR" omicsmatic.jar; cmp "$JAR" omicsmatic.jar; fi
cli() { java -Xmx2g -jar "$JAR" polyfun "$@"; }
py="$P/bin/python"
"$py" - <<'PY'
import pandas as pd
table = pd.read_parquet('snpvar_meta.chr1_7.parquet', columns=['CHR','SNP','A1','A2','BP']).iloc[:2000]
single = (table.A1.str.len() == 1) & (table.A2.str.len() == 1)
snp, indel = table[single].iloc[0].copy(), table[~single].iloc[0].copy()
snp.A1, snp.A2 = snp.A2, snp.A1
reverse = indel.copy()
reverse.A1, reverse.A2 = reverse.A2, reverse.A1
rows = pd.DataFrame([snp, indel, reverse])
rows['Z'] = [2.5, -1.25, 3.0]
rows.to_csv('orientation.tsv', sep='\t', index=False)
PY
for name in extract dcm orientation; do
    opts=(); native_opts=()
    case "$name" in
        extract) input="$E/snps_to_finemap.txt.gz" ;;
        dcm) input="$D/p090-variants.tsv" ;;
        orientation) input="$D/orientation.tsv"; opts=(--q 10 --allow-missing); native_opts=(--q 10 --allow-missing true) ;;
    esac
    "$py" "$S/extract_snpvar.py" --sumstats "$input" --out "$D/direct/$name.parquet" "${opts[@]}"
    cli --method priors --sumstats "$input" --reference-dir "$D" --out "$D/package-$name" "${native_opts[@]}"
done
(
    cd "$S"
    "$py" -c 'import sys,test_polyfun as t; assert t.is_Ckmeans_installed() and t.is_susie_installed(); t.test_polyfun(sys.argv[1],sys.executable); t.test_finemapper(sys.argv[1],sys.executable)' "$D/direct"
)
cli --method calibrate --sumstats "$E/sumstats.parquet" --source "$S" --python "$py" \
    --annotations "$E/annotations." --weights "$E/weights." --panel "$E/reference." --out "$D/package-calibrate"
cli --method finemap --sumstats "$E/chr1.finemap_sumstats.txt.gz" --source "$S" --python "$py" \
    --panel "$E/chr1" --chr 1 --start 46000001 --end 49000001 --n 383290 --max-causal 5 \
    --r-library "$R_LIBS_USER" --out "$D/package-finemap"
set +e
cli --method priors --sumstats orientation.tsv --q 10 --reference-dir "$D" --out "$D/strict"; strict=$?
cli --method priors --sumstats orientation.tsv --reference-dir "$D/unavailable-refs" --out "$D/missing-ref"; reference=$?
cli --method calibrate --sumstats "$E/sumstats.parquet" --python "$D/no-such-python" --source "$S" --out "$D/missing-python"; python_status=$?
set -e
printf '%s,%s,%s\n' "$strict" "$reference" "$python_status" > control-codes.txt
"$py" "$HERE/compare.py" "$D"
