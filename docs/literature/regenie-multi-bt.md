# Test several case-control outcomes in one REGENIE scan

Run a separate logistic association for each binary trait in a single pass through an autosomal PLINK BED panel. The command uses a common covariate design and each trait's own leave-one-chromosome-out (LOCO) predictions. It reports one result per tested trait and variant. It does not estimate a joint effect across outcomes.

**Supply the matching step-1 predictions.** The Java step-2 implementation runs without a REGENIE installation. If predictions are unavailable, use the [original fit adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) in an environment that permits it. Otherwise skip the analysis. Never fill in missing predictions with zeros.

## Run the analysis

With a verified multi-outcome fit from the original adapter, pass all traits in fitted order and the same genome build.

```sh
java -jar omicsmatic.jar regenie-tools --method bt-java --genotypes cohort --phenotype-columns Y1,Y2 --model binary-fit --genome-build b37 --allele-order last --min-mac 5 --correction firth --p-threshold 0.05 --out tested --no-config --no-log
```

With external predictions, the following example uses the synthetic control generated below. Run from the directory containing the control files. Replace the JAR path as needed.

```sh
java -jar "$JAR" regenie-tools --method bt-java --genotypes example_3chr --phenotypes phenotype_bin.txt --phenotype-columns Y1,Y2 --binary-coding 0/1 --pred-list predictions.list --missing per-trait --covariates covariates.txt --covariate-columns V1,V2,V3 --allele-order last --min-mac 1 --correction firth-approx --p-threshold 0.5 --firth-se true --approx-carriers true --out tested --no-config --no-log
```

- Supply the BED prefix without an extension. Use chromosomes 1–22, distinct known alleles and positive positions. Choose the reference explicitly. With `last`, the second BIM allele is the reference and the first is counted.
- The phenotype and optional covariate tables start with FID and IID. Use `NA` for missing values. Choose one case coding for all traits. In `0/1` the case value is 1. In `1/2` it is 2. For categorical covariates also supply `--categorical` with the selected column names.
- Use a headerless, whitespace-delimited prediction list. Each row contains one trait name and a distinct LOCO file path. Relative paths resolve against the list's directory. Each file starts with `FID_IID` and sample keys, followed by one row per chromosome of logit offsets. Check the trait assignment, cohort, allele conventions and normalization before running. A digest can verify the file but cannot determine its scientific meaning.
- `--missing complete` keeps the intersection of all traits. `--missing per-trait` keeps the union and fits each outcome on observed responses. Both remove samples missing required covariates. Use the same policy as the fit. Optional `--sex-specific male` or `female` restricts the cohort using FAM sex.
- The default is score testing. Specify a threshold for either Firth method. `--firth-se true` uses the back-calculated standard error. For approximate Firth, `--approx-carriers true` enables REGENIE 4.1.3's sparse low-count restriction. The Java default is false. See [binary testing](regenie-bt.md) for single-outcome options. BGEN, chromosome X, nonadditive tests and gene masks are outside this batch command.

## Check the results

Read `analysis-status.json`, `WARNINGS.md` and `traits.tsv` before using the results. The trait summary contains sample, case, control, tested, excluded and Firth counts. In `results.tsv`, `N` counts observed genotypes for that trait before imputation. `A1FREQ` is the frequency of the counted allele among those calls. `SCORE_LOG10P` is the initial score statistic on the negative log10 P scale. `CORRECTION` identifies the reported test. Check the minor allele count (MAC) filter and any failed corrections in `excluded.tsv`. Keep the model, input paths and individual data private.

**Exit 3 means restore the missing files and retry in a new directory. Exit 2 means correct the selection or fit.** Check identifiers, offsets, sample order, case coding, covariate rank and MAC. Each trait needs ten matched cases before complete-case and covariate filtering, and both classes after filtering. A missing eligible LOCO value, a failed null fit or a trait with no testable variants stops the batch. This is stricter than upstream behavior that can drop samples or entire traits. Individual failed Firth tests go to exclusions with no score substitution.

## Why separate runs can differ

A missing genotype receives the mean of the called genotypes in the eligible union. Allele flipping and the sparse decision are shared. Frequencies, observed counts, MAC filtering and chromosome-specific logistic fits use the samples for each outcome. Running one phenotype at a time can therefore change the calculation.

In [REGENIE 4.1.3](https://github.com/rgcgithub/regenie/releases/tag/v4.1.3), the [weight helper](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Step1_Models.cpp) assigns unit weight to masked union rows for the multi-column [Firth information matrix](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Step2_Models.cpp). Their responses contribute nothing to the likelihood or score. Java includes this fixed information in the determinant and leverage terms. The approximate one-marker fit masks those rows separately. The tests use independently implemented base R calculations with the same model.

## Catalog evidence

| Study | Binary outcomes motivating this feature |
| --- | --- |
| [P088](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/) | Cardiomyopathy under broader and stricter case definitions across biobanks |
| [P125](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695632/) | Cohort-specific depression comparisons, including age-at-onset definitions |
| [P152](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/) | 20 binary traits among 100 traits tested with REGENIE 3.1.1 |
| [P250](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/) | Baseline and MILTON-extended case definitions |
| [R048](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) | Separate Crohn disease and ulcerative colitis tests with sex and ancestry covariates |

These reports establish multiple outcomes. They do not establish one batched invocation, matching cohort definitions or exact agreement across versions. The tests use only the upstream synthetic examples.

## Reproduce the comparisons

Use Python 3.11 or newer, base R, the [pinned example files](../../src/test/resources/regenie/provenance.json), a verified 4.1.3 executable and the built JAR. In the repository root, set `REGENIE` and `JAR` to their absolute paths. Use two new directories. The checker never downloads software.

```sh
python tools/literature/regenie_bt/multi_compare.py --exe "$REGENIE" --out reference
python tools/literature/regenie_bt/multi_compare.py --jar "$JAR" --reference reference --out analyses
```

The seven cases cover complete inputs, intersected and trait-specific missingness, masked genotypes with reversed alleles and MAC filtering, full Firth, approximate Firth and carrier restriction. All 6,976 tests agreed on marker identity, allele order, called sample count and threshold-based correction choice. The upstream result table does not identify corrected rows. The checker derives those choices from the original score-only run and the specified P threshold. There were 24 exclusions. Of the 590 corrections, seven used the carrier restriction. The largest absolute difference from the independent R estimates was below 9.3 × 10⁻¹⁰.

**Numerical differences from the original executable remain.** Of 6,976 rows, 483 exceeded the existing single-outcome bounds for chi-square, including 392 that also exceeded them for negative log10 P. Two arose in score testing and 481 in approximate Firth. The maximum differences were below 0.000480 and 0.000103 respectively. The checker reports these separately, applies additional limits derived after observing this synthetic panel and verifies against R. Use the requested upstream version for exact reproduction and check borderline findings there. The [comparison record](regenie-multi-bt/RESULTS.json) includes the errors and fixture hashes.
