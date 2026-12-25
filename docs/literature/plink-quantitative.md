# Quantitative PLINK tests for proteins and metabolites

Use `plink-tools --task quantitative --engine native` for covariate-only regression, trait preparation and additive conditional scans. Java also scans entire trait panels and adjusts P values across traits. These modes need no external PLINK or R installation. For binary outcomes or predefined strata, see [native GLM](plink-strata.md). For imputed dosages see [the dosage workflow](plink-dosage.md).

## Prepare a cohort

Use a UTF-8, tab-separated file. Start the header with `fid` and `iid`, followed by the numeric predictors in the exact order specified by `--covariates`, then every quantitative trait to be tested. To omit predictors, specify `--covariates none`. Each column after the declared predictors is an outcome. Use unique column names and one row per FID/IID pair. Here is an abbreviated example.

```text
fid	iid	age	sex	protein_A	protein_B
F01	01	56	0	42.7	NA
F01	02	39	1	31.4	19.2
```

Only `NA` denotes missing data. Recode numeric missing sentinels, check units and encode categorical predictors in advance. An intercept is always included. Choose `--missing exclude` to select complete rows for each trait independently or `--missing error` to reject missing table entries. Natural log transformations require strictly positive observed levels. The phenotype and sex fields in FAM do not supply predictors.

| Model | Inputs and output |
| --- | --- |
| `no-snp` | Fit each trait jointly against the declared predictors on the input or log scale. Read the per-term estimates in `covariates.tsv`. A BED set is required only when adding fixed genotypes. |
| `prepare` | Fit predictors, rank the residuals and save `transformed.tsv`. The estimates in `covariates.tsv` describe the model before ranking. |
| `scan` | Test each eligible BIM variant for one trait. An optional `--condition-list` adds fixed variants as predictors. |
| `stepwise` | Scan one trait, add the best qualifying marker, then refit every remaining marker against all prior selections. Inspect `rounds.tsv` and `conditions.tsv`. |

For a conventional joint regression choose `--transform none` or `log`. To adjust a phenotype before testing variants, choose `residual-int` or `log-residual-int`. Specify the inverse-normal convention explicitly. The midpoint probability is `(rank − 0.5) / n`. Blom uses `(rank − 0.375) / (n + 0.25)`. Both average exact ties. Java ranks once on the eligible cohort before dropping missing genotype calls. The subsequent marker fits include an intercept and any conditioning genotypes. They omit the covariates used to prepare the trait. For a separate post-transformation confounding check, join the desired covariates by exact FID/IID to the transformed file and rerun `no-snp` with `--transform none`.

## Run a panel of traits in one pass

Use `--model scan-all` to test each variant against every eligible trait. The engine reads each target BED row once per round and reuses a covariate basis only on matching rows. Each estimate is from a separate additive regression. Sample size, exclusions, and residual degrees of freedom belong to that specific trait and marker.

Use `--model stepwise-all` for separate forward searches over the same region. Each trait starts from the same supplied conditions, selects its own leads and stops independently. A lead for one outcome remains a candidate for other outcomes. In both modes the output is ordered by round, BIM position in the file and cohort column order. The first column of `conditions.tsv` identifies the trait. Use `rounds.tsv` to distinguish a threshold stop from a step limit or a trait with no reportable results.

### Choose the transformation order

| Choice | Before testing variants | Predictors in each marker fit |
| --- | --- | --- |
| `none` or `log` | Use the original or natural log trait | Intercept, selected covariates and conditioning markers |
| `trait-int` | Rank the observed trait and transform its ranks to normal scores | Intercept, selected covariates and conditioning markers |
| `residual-int` or `log-residual-int` | Regress the original or log trait on the selected covariates and transform the residual ranks to normal scores | Intercept and conditioning markers |

With any rank transformation, choose `--rank-method midpoint` or `blom`. Ties share their average rank. The rank population is restricted to rows complete for the outcome and its selected covariates. Missing fixed or target genotypes are excluded **after** ranking. Use `--missing exclude` if some traits legitimately lack values. With `error`, any NA in the input cohort fails the command. The original single-trait modes retain their previous options.

By default every trait uses all declared covariates. If adjustment differs by outcome, list each trait once in `--trait-covariates`. The second column must be an ordered subset of the declared predictor columns, or `none`. For example, given the earlier cohort header, a two-row map could be

```tsv
trait	covariates
protein_A	age,sex
protein_B	age
```

```sh
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --model scan-all --bfile panel --genome-build GRCh37 --cohort multi.tsv --covariates age,sex --trait-covariates map.tsv --missing exclude --transform trait-int --rank-method midpoint --adjust global-bh --out panel-scan
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --model stepwise-all --bfile region --genome-build GRCh37 --cohort multi.tsv --covariates age,sex --missing exclude --transform log-residual-int --rank-method blom --initial-p 5e-8 --conditional-p 1e-6 --max-steps 10 --out panel-steps
```

**Review withheld results first.** `traits.tsv` describes preparation, and `issues.tsv` lists failed preparations and individual marker fits. A failed preparation is marked `UNREPORTABLE`, with no tests for that trait. A trait that passes preparation may still have no usable markers. Inspect its decision in `rounds.tsv`. If all tests fail the command exits 2 and publishes no estimates. To recover from a missing file (exit 3), restore the named file and retry with a new output path. Treat `transformed.tsv` and all individual records as private.

### Correct for multiple testing across traits

For `scan-all`, request `--adjust global-bh` to apply [Benjamini–Hochberg adjustment](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html) over the entire family of **reportable** marker–trait pairs. Check whether the exclusions change your intended denominator. `adjusted.tsv` includes the original P and adjusted FDR values and their negative base-10 logarithms. Underflowed raw probabilities are `NA`. The log-scale adjustment remains available. Adjustment is disabled for adaptive stepwise selection.

You can also supply a tab-separated association table with columns `trait`, `id`, `p`, and an optional fourth column `fdr` ignored during calculation. Each trait–variant pair must be unique and 0 < P ≤ 1. Restore full precision if printed probabilities have rounded to zero.

```sh
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --model adjust --associations all-tests.tsv --out adjusted
```

**Only specify `--total-tests N` for a known leading subset with a verified family size.** For example, a supplement may include only the smallest P values. The program uses the full denominator with omitted tests assigned P = 1. The bounds can be conservative. Arbitrary lists of selected markers cannot recover a study’s global FDR. Supply the complete family whenever possible. Adjustment supports up to eight million supplied rows. For larger families omit `--adjust` and use an external full-family adjustment. Separate corrections on partitions change the inference.

### What the paper checks establish

[P175](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504339/) tested 30 normalized traits with 168 candidate variants and included additional covariates for six hepatic traits. Use `trait-int` and a predictor map to express this design. Its [public supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC13504339.1/mmc2.xlsx) provides 419 significant associations across 160 variants and 19 traits. Use the ID column in Table S2 when matching S4. The authors specify global FDR. Applying BH with a denominator of 5,040 agrees with all 419 printed values within 10⁻¹⁶, assuming S4 contains the complete significant prefix. The remaining 4,621 probabilities, individual sample records, per-test N and standard errors are unavailable from S4. The exact ranking convention is unresolved.

For [P097](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695657/) choose `log-residual-int` for the stated preparation order and use a prespecified locus for each conditional search. This does not perform the paper’s initial windowing, LD clumping or confounder exclusions. The multi-trait syntax expresses independent regressions like [PLINK phenotype iteration](https://www.cog-genomics.org/plink/1.9/input#pheno). We have no evidence that either study used that specific switch.

The [batch validation record](plink-quantitative/BATCH-RESULTS.json) documents PLINK 1.9 checks on simulated observations and base R numerical comparisons. The current PLINK runtime differs from the historical P097 build. The study-sized check uses generated data for 74,854 people and 5,040 fits, including trait-specific covariates. It tests numerical behavior at that size. A second generated cohort uses the P097 dimensions of 1,260 people and 1,980 traits with eight test markers. It compares 15,840 fits to independent R regressions and verifies that the original 2,320,426 observed ranks stay fixed through marker-specific exclusions. The complete study included 5,461,287 variants. These checks do not reproduce participant-level results.

From the repository root, replace the runtime and data paths below. The first three commands require R. The first also requires PLINK 1.9. The last pair uses the [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC13504339.1/PMC13504339.1.xml) and public supplementary workbook with their original checksums. Skip any unavailable reference checks until their inputs are restored.

```sh
python -B tools/literature/plink_quantitative/verify_batch.py --jar omicsmatic.jar --plink1 /path/to/plink --work comparisons
Rscript --vanilla tools/literature/plink_quantitative/batch_scale.R /path/to/java omicsmatic.jar scale
Rscript --vanilla tools/literature/plink_quantitative/batch_wide.R /path/to/java omicsmatic.jar wide
python -B tools/literature/plink_quantitative/check_p175.py mmc2.xlsx PMC13504339.1.xml --export reported.tsv
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --model adjust --associations reported.tsv --total-tests 5040 --out reported-bounds
```

## Run the comparisons

Replace `omicsmatic.jar` with your JAR path and run from a directory containing your inputs. Each output directory must be new. The [verifier](../../tools/literature/plink_quantitative/verify.py) creates a synthetic version of these files, including the two-marker condition list, and runs the same examples.

```text
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --missing exclude --covariates age,sex,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --model no-snp --cohort multi.tsv --transform log --out joint
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --missing exclude --covariates age,sex,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --model prepare --cohort multi.tsv --transform log-residual-int --rank-method midpoint --out ranked
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --missing exclude --covariates age,sex,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --model no-snp --cohort single.tsv --transform log --bfile test --genome-build GRCh37 --condition-list fixed.txt --out fixed
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --missing exclude --covariates age,sex,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --model scan --cohort single.tsv --transform log --bfile test --genome-build GRCh37 --condition-list fixed.txt --out scan
java -jar omicsmatic.jar plink-tools --task quantitative --engine native --missing exclude --covariates age,sex,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --model stepwise --cohort single.tsv --transform log-residual-int --rank-method blom --bfile test --genome-build GRCh37 --initial-p 5e-8 --conditional-p 1e-6 --max-steps 6 --out forward
```

## Select and interpret signals

Use independently sampled participants and a quality-controlled SNP-major BED set. Match every FAM pair once, in any order. Provide the assembly explicitly. Test autosomes 1–22 with distinct variant IDs and resolved uppercase DNA alleles. The effect counts copies of BIM A1. A condition file contains one variant ID per line, with no header. A missing call for a fixed marker excludes that sample throughout that round. A missing target call excludes it only for that test. Check the sample and residual degree-of-freedom columns at each step.

The fitted coefficients, standard errors and two-sided Student t tests follow the additive [PLINK 1.9 association models](https://www.cog-genomics.org/plink/1.9/assoc). Read `results.tsv` for per-variant estimates. The log probabilities remain available as `neg_log10_p` when raw P underflows. Rank and convergence checks can differ from PLINK's correlation and VIF cutoffs. The P values are nominal. Forward selection affects inference.

**Define the search region first.** Each round selects one winner across the entire supplied fileset. Use one prespecified locus per run for a regional analysis. Exact ties follow BIM order. The first unconditioned selection needs P strictly below `--initial-p`. After any conditioning, including supplied variants, the strict cutoff is `--conditional-p`. At `--max-steps` the program makes one more scan to distinguish threshold stopping from a truncated search. This procedure does not perform automatic windowing, LD clumping or post-selection adjustment.

## Evidence from the papers

[P097](https://doi.org/10.1038/s41588-025-02413-w) describes log scaling, adjustment for age, sex and ten PCs, and inverse-normal ranking. It reports PLINK 1.90b7.1 for the protein GWAS, a covariate-only age and sex analysis, and iterative conditioning. Its spreadsheet contains 12 terms per protein. The authors used a 5 × 10⁻⁸ primary cutoff, regional lead selection, LD clumping and a 10⁻⁶ conditional cutoff. The exact rank convention and complete conditional commands are unresolved. The example choices test the mechanics. Use the [Fisher workflow](plink-fisher.md) separately for missingness.

The preparation stage also applies to the covariate adjustment and residual ranking in [R034](https://doi.org/10.1038/s41586-024-07148-y) and [P136](https://doi.org/10.1038/s41588-024-01913-5). Include fasting status for the R034 design. For P136 retain the study's sample eligibility rules and use its linear fallback only where the original mixed model failed. See the [paper-specific dosage notes](plink-dosage-papers.tsv).

## Warnings and recovery

**Read standard error, `analysis-status.json`, `WARNINGS.md` when present and `issues.tsv` before interpreting signals.** Exit 0 can include incomplete panels or a truncated search. `STEP_LIMIT` means another qualifying marker remains. `NO_USABLE_TESTS` indicates a failed round. Check collinearity, excluded calls, residual variation and sample sizes. Withheld tests contribute no evidence of absence. Exit 2 rejects invalid inputs or an analysis with no usable result. Exit 3 indicates a missing file. Correct the named problem and retry in a new directory. Keep the manifest and any individual-level files private.

For preparation and covariate fits, the limits are 100,000 rows, 4,096 traits, eight million table fields, 256 MiB of input and 1 MiB per line. Use up to 64 covariates, 64 fixed variants, 32 forward additions and 96 total predictors and additions. Scans support up to six million variants, 8 GiB of BED and 1 GiB of combined BIM and FAM. Allow memory for the variant ID set and space for all round reports. Split large trait collections by outcome. Independent marker batches can change the selected winner in a forward search.

## Reproduce the validation

Use Python 3.10 or later, a JDK, R and a local PLINK 1.9 binary. These dependencies are for validation. If a comparison runtime is unavailable, install it where permitted or skip that comparison. The Python verifier checks the workbook in memory against [its archived checksum](biostrings/P097-REFERENCES.json). Use a restored workbook path instead of `public` for offline checks. Omit the workbook switch to check simulations alone.

```text
python tools/literature/plink_quantitative/verify.py --jar build/cli/omicsmatic-0.4.1.jar --plink1 /path/to/plink --workbook public --work qt-comparison
Rscript --vanilla tools/literature/plink_quantitative/scale.R build/cli/omicsmatic-0.4.1.jar qt-scale
```

The [validation record](plink-quantitative/RESULTS.json) covers 38 covariate estimates, 497 marker tests and 1,486 transformed scores on the small simulations. The forward search selected three markers and stopped at the threshold. The [matrix check](../../tools/literature/plink_quantitative/scale.R) compares 1,980 synthetic traits across 1,260 simulated people against independent R fits. It checks 23,760 coefficients, 2,320,426 normalized values and 174,374 missing entries.

The separate published-data check confirms 364 primary and 74 conditional signals in ST3. For ST4 all 23,760 printed P values agree with the t statistics within four-significant-digit rounding intervals, assuming residual degrees of freedom equal to N minus 13. These are summary checks. The original participant-level models have not been reproduced.
