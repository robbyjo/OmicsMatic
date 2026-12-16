# GEM 1.1 gene–environment interaction scan

`gem-gwas scan` tests a set of environmental interactions for each variant in unrelated participants. It implements the robust quantitative and binary score calculations from [GEM v1.1](https://github.com/large-scale-gxe-methods/GEM/tree/58476a913f47093d28a096539ef9c2b21c0f4d44) in Java. No separate GEM installation is needed for analysis.

## Run one environment set

```sh
java -jar omicsmatic-0.4.1.jar gem-gwas scan \
  --bgen panel.bgen --phenotypes traits.tsv --trait trait --type quantitative \
  --exposures score,age,sex --covariates pc --set-name set1 --out quantitative
```

```sh
java -jar omicsmatic-0.4.1.jar gem-gwas scan \
  --bgen panel.bgen --phenotypes traits.tsv --trait case --type binary \
  --exposures score,sex --adjust-interactions age --covariates pc --out binary
```

These examples use the column names in the [synthetic check](literature/gem-gwas/verify.py). Replace them with the appropriate columns for the study. Use a fresh output directory per run.

* Supply biallelic, diploid BGEN layout 2 records. The additive dosage counts copies of the second allele. The reader uses the BGEN variant ID, falling back to rsID and then to coordinates and alleles. The one-based record index distinguishes repeated IDs.
* Supply embedded sample IDs or `--samples FILE` with a tab-separated `sample_id` column in BGEN order. When both exist they must agree. The phenotype TSV needs unique `id` values and finite numeric fields. Use 0 and 1 for a binary trait. Exact matching allows row reordering. To analyze just the overlapping complete records, explicitly choose `--sample-mode matched` and mark missing fields as `NA`.
* Include tested variables in `--exposures`, adjustment-only interactions in `--adjust-interactions` and main effects alone in `--covariates`. Each list uses comma-separated names and the roles must be disjoint. All three groups contribute main effects. The intercept is automatic. Construct indicator columns and any nonlinear terms beforehand.
* The default minor allele frequency threshold is 0.001. The maximum missing genotype fraction is 0.05. Override these with `--maf` and `--max-missing`. Check `excluded.tsv` for filtering or unstable variant fits.

**Binary outcomes with missing dosage require care.** The [v1.1 source](https://github.com/large-scale-gxe-methods/GEM/blob/58476a913f47093d28a096539ef9c2b21c0f4d44/src/ReadBGEN.cpp#L1132-L1163) writes an unweighted genotype mean into a buffer after weighting observed dosages for logistic regression. This affects the estimates. Java preserves that convention and reports affected tests. Use `--max-missing 0` to exclude such variants. Missing quantitative genotypes use the observed mean.

## Read the statistics

Java fits one linear or logistic null model, then processes one variant at a time. After residualizing genotype and interaction columns against the null design, it removes the genotype and adjustment interactions from the tested interactions. The sandwich covariance uses squared null residuals. The joint statistic sums the marginal and interaction statistics, following [GEM's robust branch](https://github.com/large-scale-gxe-methods/GEM/blob/58476a913f47093d28a096539ef9c2b21c0f4d44/src/ReadBGEN.cpp#L1385-L1543).

| Column in `results.tsv` | Interpretation |
| --- | --- |
| N_Samples and AF | Observed genotype count and second-allele frequency before filling missing dosages |
| Beta_Marginal, Var_Beta_Marginal, SE_Marginal | Marginal effect, robust variance and standard error |
| Beta_Interaction_i, SE_Interaction_i | Interaction estimate and robust standard error in exposure-list order, numbered from 1 |
| Var_Beta_Interaction_i_j | Robust covariance of interactions i and j |
| ChiSq_Marginal, ChiSq_Interaction, ChiSq_Joint | Statistics with 1, k and k + 1 degrees of freedom for k tested exposures |
| P_Value_Marginal, P_Value_Interaction, P_Value_Joint | Upper-tail probabilities. Use P_Value_Interaction for the environment-set test. |

`--set-name LABEL` writes `interaction-tails.tsv` for [high-precision recovery and Cauchy combination](rmpfr.md). Each row carries the BGEN SHA-256 plus record index as the group, the set label, chi-square statistic and degrees of freedom. Use distinct labels, the same BGEN, target trait and intended sample population across sets. Check coverage before combining tables with a single header. Grouping keys identify genotype records only. GEM returns NaN for a zero test statistic. The optional tail table omits undefined interactions. Very small probabilities may round to zero while their chi-square values remain usable.

## Scope and diagnostics

The [R040 study](https://www.nature.com/articles/s41586-025-10054-6) used robust GEM analyses for quantitative and dichotomous traits. Match the relevant cohort's main effects and interactions, including genetic PCs, age terms, sex where applicable, population-specific covariates and any trait-specific medication terms. The examples above demonstrate the interface. They do not reconstruct those cohorts. The paper's separate Firth logistic refits for significant binary hits, survival models, across-set combination and environment ranking are outside this scan. Review binary case imbalance and perform the appropriate follow-up before reporting a hit.

**SKIP3** means a file, sample axis or eligible variant set is missing. Restore the inputs and check the frequency and missingness criteria. **FAIL2** means invalid data, a mismatched sample axis, an unestimable design or another failed calculation. Check for constant columns, redundant interactions, separation and phenotype coding. Read `WARNINGS.md` when present. A singular variant appears in the exclusions table if other tests succeeded. A non-estimable null or an entirely singular scan produces no estimates.

## Verification

The [comparison script](literature/gem-gwas/verify.py) generates two synthetic 600-person panels. It compares the Java command with twelve original GEM 1.1 runs, including reversed phenotype order, hard calls, fractional dosages, missing genotypes, nuisance interactions and both outcome types. Of five variants per panel, one monomorphic variant is filtered. The 48 retained tests yielded 608 numeric comparisons against the upstream six-significant-digit output. [Validation details](literature/gem-gwas/VALIDATION.json)

For this independent check only, provide a trusted build of the [pinned upstream release](https://github.com/large-scale-gxe-methods/GEM/releases/tag/v1.1) with its Boost, BLAS and LAPACK dependencies. The original reference used GCC 13 with the project's makefile options, the standard math header included at compilation and the README's LAPACK/BLAS alternative. Its version query prints 1.1 and exits with code 1. Run the check on Linux with Python 3.12 and Java 17 or later on PATH.

```sh
python3 -B docs/literature/gem-gwas/verify.py /path/to/GEM build/cli/omicsmatic-0.4.1.jar
```

The test uses small synthetic panels and does not benchmark biobank-scale runtime. The native reader supports layout 2. Layout 1, related samples, multiallelic variants and haploid calls require separate handling.
