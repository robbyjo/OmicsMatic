#!/usr/bin/env bash
set -euo pipefail
D=$(realpath "${1:?new controls directory}")
J=$(realpath "${2:?jar}"); P=$(realpath "${3:?prefix}")
cd "$D"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 - <<'PY'
from pathlib import Path
ids=["S%02d"%i for i in range(36)]
with open("fixture.vcf","w") as o:
    o.write("##fileformat=VCFv4.2\n##contig=<ID=22,length=51304566>\n##FILTER=<ID=LowQual,Description=\"Low quality\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    o.write("\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT"]+ids)+"\n")
    for i in range(8):
        g=["0/0"]*36
        for j in [i+1,i+6]:g[j]="0/1"
        if i==1:g[0]="./."
        o.write("\t".join(["22",str(i+1),".","A","G",".","LowQual" if i==4 else "PASS",".","GT"]+g)+"\n")
Path("samples.tsv").write_text("sample\tphenotype\n"+"".join(s+"\t"+str((k*7)%11)+"\n" for k,s in enumerate(ids)))
PY
Rscript --vanilla -e 'SeqArray::seqVCF2GDS("fixture.vcf","fixture.gds",verbose=FALSE)'
run() { java -jar "$J" metastaar --method worker --gds "$D/fixture.gds" --samples "$D/samples.tsv" --build fixture \
        --study A --trait T --family gaussian --chr 22 --start 1 --end 8 --cov-maf 0.5 "$@"; }
set +e
run --r-library "$P/library" --out strict > strict.log 2>&1; strict=$?
run --r-library "$D/absent-library" --out no-library > no-library.log 2>&1; missing=$?
set -e
test "$strict,$missing" = "2,3"
test ! -e strict/results && test ! -e no-library/results
grep -q 'Missing genotypes' strict/WARNINGS.md
grep -q 'SKIPPED' no-library/WARNINGS.md
run --missing major --r-library "$P/library" --out pass > pass.log 2>&1
run --missing major --qc all --r-library "$P/library" --out all > all.log 2>&1
Rscript --vanilla - <<'RS'
get <- function(d) read.delim(file.path(d,"results/worker.tsv"))
a <- get("pass"); b <- get("all")
file <- "results/GTSinvG.rare.T.A.chr22.segment1.Rdata"
getm <- function(d) {env <- new.env();n <- load(file.path(d,file),env);env[[n]]}
stopifnot(a$imputed==1,b$imputed==1,a$nonpass==1,b$nonpass==0,nrow(getm("pass"))==7,nrow(getm("all"))==8)
RS
printf '%s\n' '{"strict_missing":2,"missing_runtime_library":3,"resolved_missing_calls":1,"pass_covariance_rows":7,"all_covariance_rows":8}' > control-results.json
