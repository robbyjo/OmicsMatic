# shaPRS for two GWAS summary tables

Use the native `shaprs` commands to combine estimates for the same SNP across two related traits or populations. A is the target (proximal) and B supplies additional information (adjunct). The output is a table of effects for downstream scoring. Estimating individual scores requires a separate method, data and validation.

**Before using results**, read `WARNINGS.md`, `audit.tsv` and `fits.tsv`. The package default retains unmatched proximal estimates, including ambiguous and incompatible alleles, unchanged at the end of both output tables. These rows have no fitted weights. For comparisons on shared variants, specify `--use-proximal-for-missing false`. Check the assembly and measured alleles in both studies.

## Run the original package examples

Use a current OmicsMatic executable JAR, a fresh output directory per command and the [authors’ example files](https://github.com/mkelcb/shaprs/tree/db1f068ae42b22fd576b98c2e66995d69cd4adf3/inst/extdata). No R installation is required at run time. The first command blends all seven SNPs. The second keeps the five variants common to both files.

```sh
java -jar omicsmatic.jar shaprs blend --proximal phenoA_sumstats --adjunct phenoB_sumstats --out example --no-config --no-log
java -jar omicsmatic.jar shaprs blend --proximal phenoA_sumstats --adjunct phenoB_sumstats_missing --use-proximal-for-missing false --out common --no-config --no-log
java -jar omicsmatic.jar shaprs rho --cases-a 5400 --controls-a 10308 --cases-b 4647 --controls-b 10308 --shared-controls 10308 --out shared --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper R048 --id shaprs --out study --no-config --no-log
```

### Input and estimates

Use whitespace-delimited plain or gzipped tables with this exact header.

```text
chr pos SNP A1 A2 Freq1.Hapmap b se p N
```

Use unique SNP IDs, identical chromosome names and base positions across shared SNPs, two different uppercase A/C/G/T alleles, finite effects on A1 and positive SE and N. Supply P and frequency in [0,1]. The package’s literal `X` is accepted for unknown frequency. Resolve duplicates, missing values, indels and build disagreements before analysis. The command rejects these inputs to avoid unintended joins or changes in the analysis population.

By default, the command excludes A/T and C/G pairs from fitting, matches complementary strands, and reverses the adjunct effect for swapped alleles. With `--discard-ambiguous false`, both inputs must be on the same strand. Only direct and swapped matches qualify.

* `weights.tsv` gives each fitted SNP’s local false discovery rate, raw heterogeneity statistic Q (column `Qval`), upper-tail probability `Phet`, standard errors, oriented allele labels and both overlap settings. Match rows by SNP ID. OmicsMatic keeps proximal order. Upstream R sorts the intermediate weight table.
* `meta.tsv` contains inverse-variance estimates with the shaPRS overlap correction. `shaprs.tsv` contains blended effects, uncertainty, two-sided normal P values and rounded sample sizes. Both preserve target allele coding.
* `fits.tsv` reports each fit’s null fraction and number of variants with local FDR below one. The [qvalue implementation](../../src/main/java/org/jlinalg/cli/QvalueNative.java) uses current R density coordinates by default. Choose `--density-coordinates pre-4.4` for the older density grid. A fixed `--pi0` is an explicit sensitivity analysis.

[shaPRS 1.21](https://github.com/mkelcb/shaprs/blob/db1f068ae42b22fd576b98c2e66995d69cd4adf3/R/shaPRS.R) uses the local FDR as the **meta-analysis weight**. Its complement multiplies the target estimate. The heterogeneity variance is `SE_A² + SE_B² − 2ρ SE_A SE_B`. For precisions x and y, the meta variance is `(x + y + ρ√(xy))/(x + y)²`. The single overlap term follows the original R function. The blended variance includes covariance with the proximal estimate. Use the package convention when interpreting the weight symbols in [Supplemental Methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC11179256.1/mmc1.pdf#page=19).

## R048 inflammatory bowel disease panel

```sh
java -jar omicsmatic.jar shaprs ibd --proximal cd.tsv --adjunct uc.tsv --hapmap3 hm3.txt --rho 0.2418 --out cd-fit --no-config --no-log
```

Append `INFO AF` to both summary tables. AF is the reference frequency for quality control. Use the appropriate effective sample size for N. Supply one HapMap3 SNP ID per line without a header. Both studies must pass INFO ≥ 0.8 and the [binary-trait dispersion checks](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/main/R/LDpred2_QC.R#L66-L77). These compare `2 / sqrt(N × SE²)` to `sqrt(2 AF (1 − AF))`.

For shared, aligned, nonambiguous variants, selection uses a separate local FDR fit for each supplied chromosome. A SNP is retained if present in HapMap3 or its local FDR is strictly below one. Inspect `selection.tsv` for these first-pass decisions. The final fit pools the selected SNPs. Reverse the inputs for the other target.

**Overlap requires a study-specific choice.** The [AJHG script](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/IBD_reNewWave_AJHG.sh#L37) uses 0.2418. Its call passes a correlation as argument three where the [posted adjustment wrapper](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/main/R/shaPRS_adjust_wrapper.R) expects a filename. The actual deployed adjustment cannot be inferred. By default both steps use `--rho`. Set `--adjust-rho` separately only with justification. Both correlations must be strictly between −1 and 1. The `rho` command estimates correlation from shared controls under separate case groups. It does not determine which correlation the study actually used.

## Signed LD blocks

```sh
java -jar omicsmatic.jar shaprs ld --weights example/weights.tsv --ld-a a.ld --ld-b b.ld --out block --no-config --no-log
```

Use independent studies and signed correlations, with each input block in the same variant order. Each matrix starts with `SNP id1 id2 ...`, then one row per SNP starting with its ID. Encode dosages for the alleles in `A1.x` and `A1.y` respectively. Verify those labels against the LD maps before using this command. The calculation reverses the sign when a pair has one reversed SNP. The output `ld.tsv` is in target orientation. This implements the dense LDRefBlend calculation. Provide aligned blocks separately and allow memory proportional to the square of the block size. RDS conversion, map construction and downstream score fitting are separate tasks.

## Warnings and validation

**SKIP3** indicates an unavailable input. Restore the named file. **FAIL2** indicates a malformed input, invalid option or failed estimate. Check ID uniqueness, positions, valid SEs, panel membership and sample overlap. If no heterogeneity P reaches 0.95 in a fitted family, review the full set of markers and filtering before retrying. Do not fill unavailable weights with zero or one. Use a fresh output folder after fixing the cause.

[Original R controls](../../tools/literature/shaprs/oracle.R) and the [packaged comparison](../../tools/literature/shaprs/compare.py) test the package examples, 2,200 public effect pairs with controlled sample sizes, allele changes and overlap, a synthetic three-chromosome selection, shared controls and a signed LD block. The study [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) does not specify the software version. These tests do not reproduce the study cohorts or their predictive performance.

Use R with Matrix and qvalue 2.44.0. Put `R/shaPRS.R`, `DESCRIPTION`, `inst/extdata/phenoA_sumstats`, `phenoB_sumstats`, `phenoB_sumstats_missing` and `pop_adjustinput` from the pinned repository in a single directory named `refs`, using their basenames. Run from the project root.

```sh
Rscript --vanilla tools/literature/shaprs/oracle.R refs oracle
python tools/literature/shaprs/compare.py --jar omicsmatic.jar --oracle oracle --out comparison
```
