# MetaSTAAR rare-variant meta-analysis

OmicsMatic runs MetaSTAAR 0.9.6.3 to create cohort score statistics and sparse trait-weighted covariance blocks, then combines independent cohorts for variant-set testing. It supports quantitative and binary phenotypes, covariates, sparse relatedness matrices, annotation PHRED weights and the original burden, SKAT, ACAT-V and omnibus tests. The two reviewed papers used MetaSTAAR as a benchmark for Meta-SAIGE and REMETA. [Original implementation](https://github.com/xihaoli/MetaSTAAR/tree/d03e9c280744eef5ab2605fcfb7feaecd464b303) · [Paper records](literature/metastaar-studies/SOURCE-ROLES.json)

## Create a cohort’s summary files

Supply a diploid SeqArray GDS on one autosome and a tab-delimited sample sheet. The required columns are `sample` and `phenotype`. The requested samples may form a subset of the GDS. OmicsMatic aligns the phenotype and covariates to the genotype IDs before fitting the null model. Use 0 and 1 for a binary phenotype. Omit `--covariates` for an intercept-only analysis. For related samples, supply a symmetric sparse GRM as Matrix Market and its sample IDs, one per line, using `--kinship` and `--kinship-ids`.

```sh
P="$HOME/.local/opt/omicsmatic/metastaar/0.9.6.3"
java -jar omicsmatic.jar metastaar --method worker \
  --gds cohort-a.gds --samples cohort-a.tsv --study A --trait LDL \
  --family gaussian --covariates age,sex --build GRCh37 \
  --chr 22 --start 20000000 --end 20800000 --cov-maf 0.05 \
  --r-library "$P/library" --out worker-a
```

The original worker takes reference-allele dosage and reports alternate-allele counts, minor-allele scores, per-variant variance and covariate projections. OmicsMatic reads biallelic hard calls from GDS block by block. The default segment is 500,000 bases and the default stored covariance precision is three significant digits. The program reads neighboring segments together to retain cross-boundary LD. For a cohort distribution, share the complete `results/` directory with its checksum index. It contains summary statistics and trait-dependent covariance files. Use appropriate access controls for cohort results.

## Combine cohorts and test sets

Make a one-column TSV with header `results` and one worker results directory per row. Relative paths resolve beside this TSV. Use independent cohorts, harmonized alleles, the same genome build and trait definition, and worker intervals covering every requested variant. Each worker may use its own sample size and covariates. The original merge uses sample sizes and assumes variants absent from a cohort's summaries are monomorphic. Verify coverage and callability before supplying cohorts.

The set TSV starts with `set`, `chr`, `pos`, `ref` and `alt`. Include one row per variant per set. Additional columns supply nonnegative annotation PHRED scores. Positions and alleles must match the GDS. The original merge selects by position. OmicsMatic then matches the exact allele pair and aligns annotations to the order of the merged scores.

```sh
java -jar omicsmatic.jar metastaar --method meta \
  --cohorts cohorts.tsv --sets coding-sets.tsv --rare-maf 0.001 \
  --r-library "$P/library" --out pooled
```

Read `pooled/results/tests.tsv` for named p-values and cumulative minor allele counts. `variants.tsv` lists the contributing variants, pooled MAFs, scores and variances. `sets.tsv` shows requested and eligible counts and identifies sets without enough variants. Cohort covariance thresholds and the pooled frequency cutoff are separate parameters. Source behavior uses a strict pooled MAF comparison. No case-control saddlepoint adjustment is performed. Conditional association testing requires a different MetaSTAAR protocol.

## Warnings and required actions

- **Missing runtime — exit 3.** Install the scientific packages in a private library on an authorized machine or supply an existing library and `--rscript`. When installation is unavailable, the command skips analysis and writes `WARNINGS.md`. Each retry requires a fresh output directory.
- **Missing genotypes — exit 2 by default.** Supply complete calls, or choose `--missing major` to impute each missing call with that cohort’s major homozygote. The manifest and worker summary identify that choice. An entirely missing site requires upstream QC.
- **Variant filters and allele direction.** The default `--qc pass` uses PASS records in covariance and set tests. Worker scores also retain the filter labels of polymorphic variants. Use `--qc all` only for a deliberately selected variant panel. Conflicting reference alleles and opposing minor-allele directions in an eligible set require harmonization before meta-analysis. The declared build is a user-supplied label.
- **Binary traits and relatedness.** Inspect case counts and model warnings. P106 reported inflated type I error for MetaSTAAR-like analyses under severe case-control imbalance. Check sparse-GRM variance estimates and convergence before using related-cohort results. A fit failure withholds results and returns exit 2. [Meta-SAIGE study](https://doi.org/10.1038/s41588-025-02403-y)
- **Published timing differences.** For 179,176 participants, dividing the Figure 4 CSV’s MetaSTAAR time fields by the corresponding Meta-SAIGE fields gives 2.32, 1.15 and 9.42 for scores, LD and meta-analysis. The article text gives 8.1, 6.5 and 24.7. The downloaded Extended Data Figures 3 and 7 CSVs are byte-identical and list 1,715 variants at that sample size. The methods give 990 for MSH6. Use the named source fields when citing these timings. P127’s Table 1 separately reports 75.16 minutes, 30.63 Gb of memory and 4.93 Mb of storage for its 200,000-participant MetaSTAAR chromosome 20 benchmark. These are authors’ measurements on controlled cohorts. [Meta-SAIGE study](https://doi.org/10.1038/s41588-025-02403-y) · [REMETA study](https://doi.org/10.1038/s41588-025-02390-0)

## Runtime and reproducibility

The validated Linux installation uses R 4.6.2, MetaSTAAR 0.9.6.3, STAAR 0.9.7, GMMAT 1.4.2 and SeqArray 1.52.0. For a new installation, provide R with development headers, a C++ toolchain and the listed CRAN/Bioconductor dependencies including SeqArray, GENESIS, Matrix, gdsfmt, Rcpp, RcppArmadillo, dplyr, MASS, expm, CompQuadForm and foreach. Run `bash tools/literature/metastaar/install.sh PRIVATE_PREFIX NEW_BUILD_DIR`. The installer verifies three source archives. For the historical STAAR dependency it updates 21 generated Rcpp error-format calls so they compile with the host’s format-security checks. Version 0.9.6.3 is explicitly reported by P127. P106 does not specify its MetaSTAAR edition. [Installer](../tools/literature/metastaar/install.sh) · [Validation record](literature/metastaar-studies/QUALIFICATION.json)

The public comparisons use synthetic phenotypes on real genotypes. At 1,092 chromosome 22 samples, the comparison covers three disjoint cohorts, binary and quantitative fits, a separate sparse-GRM fit, two-segment sets and annotated and unannotated tests. A second comparison uses the public 2,504-person Phase 3 panel at TTN, MSH6 and a chromosome 20 GNAS locus. The gene sets use biallelic PASS SNPs overlapping canonical coding intervals. The authors’ UK Biobank exome masks, participants and measured resource use require separate data access. [Comparison code](../tools/literature/metastaar/compare.R) · [Independent gene calculations](../tools/literature/metastaar/check_genes.R) · [Public Phase 3 collection](https://www.internationalgenome.org/data-portal/data-collection/phase3)

Restore public data from the generation-specific manifest. For each desired entry, use `gcloud storage cp 'URI#GENERATION' destination` and verify its recorded byte size and SHA-256. The coding-region archive contains the three small VCFs, exact BED intervals and source provenance. Extract it in a new directory before running the gene comparison. The chromosome 22 fixture is the identified SeqArray example. [GCS generations and source URLs](literature/metastaar-studies/REFERENCE-GCS.json) · [Gene input sources](literature/metastaar-studies/gene-sources.json)

To repeat the checks, create a new working directory and run `Rscript tools/literature/metastaar/prepare.R DIR`, followed by `bash tools/literature/metastaar/qualify.sh DIR JAR PRIVATE_PREFIX` and `Rscript tools/literature/metastaar/compare.R DIR PRIVATE_PREFIX`. For the separate coding intervals use `bash tools/literature/metastaar/genes.sh EXTRACTED_DIR JAR PRIVATE_PREFIX` and `Rscript tools/literature/metastaar/check_genes.R EXTRACTED_DIR PRIVATE_PREFIX`. Run `bash tools/literature/metastaar/controls.sh NEW_DIR JAR PRIVATE_PREFIX` in an existing empty directory to repeat missing-data and QC checks.
