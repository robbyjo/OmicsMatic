# P242 used univariate MAPIT as a comparator

P242 reports using the R package mvMAPIT for the original, single-trait marginal epistasis test. For a focal SNP the test considers its aggregate interactions with other variants in the background set. The paper names the package and states that it used defaults unless specified. The executable version, exact R call and selected UK Biobank participant identifiers were unavailable. The README inside the authors’ DOI-archived SME 0.0.1 package cites mvMAPIT 2.0.3, the release current at publication. Its public R function defaults to the normal test. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461027/) · [Study software source](https://github.com/lcrawlab/sme/tree/d94c885c3836b69e39cea984882056b727d7fb0b) · [Frozen corpus audit](STUDY-SOURCE-ROLES.json)

Across the 250 frozen full-text XML files, P242 alone contains the package name or the standalone method name MAPIT. Nine canonical paragraphs contain matches. Methods paragraph 30 establishes the applied software use. Figure 2 extrapolates the full-cohort MAPIT runtime from runs with up to 20,000 participants. The P242 biobank null-calibration section explicitly excludes MAPIT for computational reasons. [Source roles](STUDY-SOURCE-ROLES.json)

## Published UK Biobank results

The authors first used SME to analyze 349,411 individuals and 543,813 genome-wide SNPs. They tested selected SME associations with MAPIT in a random 10,000-participant subset. Table 2 reports nine hematology trait–SNP comparisons. Supplementary Table S3 adds two for height and urate. Table S12 independently repeats all eleven printed MAPIT P values. Three fell below 0.05 and none below the authors’ genome-wide threshold of 5 × 10⁻⁸. The selection restricted these comparisons to loci identified by SME. [Author-reported comparisons](STUDY-REPORTED.json) · [Published supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12461027.1/mmc1.pdf)

| Trait | SNP | Published MAPIT P | Source |
|---|---|---:|---|
| MCH | rs4711092 | 0.47 | Table 2 |
| MCH | rs9366624 | 0.00937 | Table 2 |
| MCH | rs9461167 | 0.00305 | Table 2 |
| MCH | rs9379764 | 0.21 | Table 2 |
| MCH | rs441460 | 0.36 | Table 2 |
| MCH | rs198834 | 0.00183 | Table 2 |
| MCH | rs13203202 | 0.13 | Table 2 |
| MCV | rs9276 | 0.18 | Table 2 |
| MCV | rs9366624 | 0.16 | Table 2 |
| Urate | rs75372872 | 0.22 | Table S3 |
| Height | rs9467442 | 0.07 | Table S3 |

The eight genome-wide CSVs in the authors’ Zenodo release contain SME summaries. The eleven corresponding full-precision SME P values agree with the printed SME values to the reported rounding. Six CSVs have 543,813 data rows. The MCH GWAS-mask CSV contains 543,213 rows and the urate CSV contains 543,413. Table S12 reports a missing FAME result for the MCV–rs9276 comparison alongside a finite MAPIT P value of 0.18. [Per-table counts and comparisons](STUDY-REPORTED.json) · [Versioned archive](https://doi.org/10.5281/zenodo.15733563)

**Historical UK Biobank recomputation skipped.** This project had no authorized participant-level panel or original 10,000-person subset for those fits. A historical rerun requires independently authorized, matched genotypes and quantitative traits, the original sampling record and the preprocessing and analysis settings. [Data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461027/#sec5)

## Computation on the authors’ public simulated panel

The P242 deposit contains an archived `sme_0.0.1.tar.gz`. Inside it, the authors’ `test-mme.R` pairs `test.bed` with `test_h2_0.5.pheno`. This software test provides 200 simulated samples, 100 polymorphic markers, a quantitative trait and four covariates. All 20,000 A1 dosages from binary PLINK matched both independent deposited text representations. All 200 unique family IDs and their order agree across genotypes, phenotype and covariates. FAM individual IDs are all 1 and the phenotype individual ID repeats its family ID. A composite FID/IID join matches one row. The study-preparation driver uses the verified family IDs. [Source preparation](STUDY-INPUTS.json) · [Versioned archived software](https://doi.org/10.5281/zenodo.15733563)

The qualification fits all 100 markers with and without the four supplied covariates, plus six named focal markers using all 100 as background. Each design runs with the literal package default, explicit normal, hybrid and Davies tests. Both unmodified R releases (2.0.3 and 2.0.4) produced finite results for all 824 focal rows per release. Without covariates 10 of 100 normal-test P values and four hybrid or Davies P values fell below 0.05. With the four supplied covariates these counts were 13 and five. These numerical results concern the authors’ simulated software example. The original Java comparison left rs56 unresolved in the four-covariate Davies run. Both R releases returned P = 0.3278811048571. The corrected JAR recovered P = 0.327881104857146 in the full panel and in a separate rs56-only test that retained all 100 background markers. Both runs recorded the native status `DAVIES_EIGENSOLVER_RETRY`. All 39 packaged operations passed. Across the 12 design/test combinations, the maximum native-to-original absolute difference was 8.42 × 10⁻¹³ in P and 5.28 × 10⁻¹⁴ in PVE. Both original adapters reproduced their direct R P and PVE values exactly. [Initial comparison](STUDY-QUALIFICATION-BASELINE.json) [Qualification](STUDY-QUALIFICATION.json)

## Reproduce the verification

Use Python 3.11 or later with PyMuPDF 1.26.4 for the supplemental PDF. Each entry in the reference manifest contains an exact-generation restore command, byte count and SHA-256. Restore the ZIP, PDF and XML into `P242_STAGE`. In the following commands `TOOLBOX` is this repository, `JAR` is the tested executable and `ORIGINAL_ROOT` contains `deps`, `lib203` and `lib204` with the two original package installations. Use a new destination for each analysis. [Reference restoration](STUDY-REFERENCES.json)

```sh
set -eu
: "${P242_STAGE:?}" "${TOOLBOX:?}" "${ORIGINAL_ROOT:?}" "${JAR:?}"
tools="$TOOLBOX/tools/literature/mvmapit"
cd "$P242_STAGE"
gzip -c PMC12461027.xml > PMC12461027.xml.gz
python3 "$tools/study_reported.py" --stage . --out STUDY-REPORTED.json
python3 "$tools/study_prepare.py" --archive supplement-v0.0.2.zip --out panel
export R_LIBS="$ORIGINAL_ROOT/deps" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript --vanilla "$tools/study_direct.R" panel 2.0.3 "$ORIGINAL_ROOT/lib203" verified-203
Rscript --vanilla "$tools/study_direct.R" panel 2.0.4 "$ORIGINAL_ROOT/lib204" verified-204
python3 "$tools/study_qualify.py" --stage . --jar "$JAR" \
  --jar-sha256 974e9c700fda9d4a163de1a606cf4316562d977d6f81e043c2703f504800c069 \
  --original-root "$ORIGINAL_ROOT" --out packaged
```

Post-publication cleanup recovered **1,646,456,832 bytes (1.53 GiB)** across the Windows build and two Linux validation directories. The Linux measurements were taken sequentially on a shared filesystem. Reusable source archives and study reference data have exact-generation recovery commands. [Windows build cleanup](CLEANUP-BUILD.json) · [Study cleanup](STUDY-CLEANUP.json) · [Original runtime cleanup](CLEANUP-ORIGINAL.json)
