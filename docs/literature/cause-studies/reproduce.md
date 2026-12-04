# Reproduce the CAUSE comparisons

Use the CAUSE 1.2.0 and loo 2.4.1 installation listed in the dependency lock. The validated source tarballs had SHA-256 `931c1f8bbdcb27557deb5e56cee1432334ad718269b430fd76e0183a646fed50` and `bc21fb6b4a93a7e95ee1be57e4e787d731895fb8b4743c26b30b43adee475b50`, respectively. Export `OMICS` as the absolute path to the built executable JAR and `SCRIPTS` to `tools/literature/cause_studies`. Start in an empty directory on a host with R, Python 3.11 or newer, PLINK 2, and access to the reference objects. [Package lock](PACKAGE-LOCK.tsv) · [Reference manifest](REFERENCE-GCS.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/cause/a7a2889088fbd016/references.tar.gz#1796368262713370' references.tar.gz
echo 'a7a2889088fbd01685f4eaa23ff4ce0523b6aeee99e5b96e31b91c79cd80d334  references.tar.gz' | sha256sum -c -
tar -xzf references.tar.gz
private="$HOME/.local/opt/omicsmatic/cause/1.2.0"
export R_LIBS_USER="$private/loo-2.4.1:$private/library"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RCPP_PARALLEL_NUM_THREADS=1
Rscript --vanilla "$SCRIPTS/reference.R" forward
Rscript --vanilla "$SCRIPTS/reference.R" reverse
java -jar "$OMICS" cause-mr --merged LDL_CAD_merged.RDS --direction forward \
  --variants reference-forward/candidates.txt --nuisance-count 1000000 --q-beta 10 --out packaged-forward
java -jar "$OMICS" cause-mr --merged LDL_CAD_merged.RDS --direction reverse \
  --variants reference-reverse/candidates.txt --nuisance-variants reference-reverse/nuisance.txt \
  --q-beta 2,10,100 --out packaged-reverse
```

Restore the three `1000G_eur_chr22` objects from their exact generations in the GCTB tutorial manifest as `panel/eur.bed`, `panel/eur.bim` and `panel/eur.fam`. Verify their SHA-256 values against that manifest. PLINK 2.00a6 (23 November 2023) supplied the independent clumper. [Panel versions and checksums](../gctb205-source-audit/TUTORIAL-REFERENCE-GCS.json)

```sh
Rscript --vanilla "$SCRIPTS/panel_reference.R" prepare
plink2 --bfile panel/eur --clump reference-panel/clump.tsv --clump-p1 0.001 --clump-p2 0.001 \
  --clump-r2 0.01 --clump-kb 250 --out reference-panel/plink
Rscript --vanilla "$SCRIPTS/panel_reference.R" fit
java -jar "$OMICS" cause-mr --exposure reference-panel/exposure.tsv --outcome reference-panel/outcome.tsv \
  --ld-reference panel/eur --ld-r2 0.01 --ld-kb 250 --nuisance-variants reference-panel/nuisance.txt --out packaged-panel
python3 -B "$SCRIPTS/paper_tables.py"
java -jar "$OMICS" cause-mr --replay dcm.tsv --out paper-dcm
java -jar "$OMICS" cause-mr --replay mdd.tsv --out paper-mdd
```

Run the failure and warning controls before the final comparison. The first command must exit 3 and the second must exit 2. Each produces a warning record and withholds results. The third deliberately uses fewer than 100,000 nuisance markers.

```sh
java -jar "$OMICS" cause-mr --merged LDL_CAD_merged.RDS --variants reference-forward/candidates.txt \
  --rscript "$PWD/absent-Rscript" --out skip || test "$?" -eq 3
java -jar "$OMICS" cause-mr --replay reference-panel/clump.tsv --out bad || test "$?" -eq 2
java -jar "$OMICS" cause-mr --exposure reference-panel/exposure.tsv --outcome reference-panel/outcome.tsv \
  --ld-reference panel/eur --ld-kb 250 --ld-r2 0.01 --nuisance-count 20000 --out warning > short-warning.log 2>&1
Rscript --vanilla "$SCRIPTS/qualify.R"
```

The comparison writes `QUALIFICATION.json`. The two workbooks contain published model summaries. The LDL/CAD and chromosome 22 runs exercise model fitting with public human data. [Saved results](QUALIFICATION.json)
