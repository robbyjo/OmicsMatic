# Fit quantitative REGENIE predictions in Java

Use `regenie-tools --method qt-fit-java` for a single quantitative trait on autosomal, biallelic, hard-called PLINK data. The command runs without installing REGENIE. The fitted directory contains the selected phenotype and covariates, sample identifiers and chromosome predictions. **Keep it private. Review exclusions in `WARNINGS.md` before using the model.**

## Fit and test

The following shell commands use the upstream synthetic example in this repository. Set `JAR` to the executable JAR and choose fresh output directories. The example uses b37 as a declared build. Verify the assembly of real panels separately.

```sh
DATA=src/test/resources/regenie
java -jar "$JAR" regenie-tools --method qt-fit-java \
  --genotypes "$DATA/example_3chr" --allele-order last --genome-build b37 \
  --phenotypes "$DATA/phenotype.txt" --phenotype-columns Y1 \
  --covariates "$DATA/covariates.txt" --covariate-columns V1,V2,V3 \
  --rint false --block-size 100 --folds 5 --out fit --no-config

java -jar "$JAR" regenie-tools --method qt-java \
  --model fit --genome-build b37 --phenotype-columns Y1 \
  --genotypes "$DATA/example_3chr" --allele-order last --min-mac 1 \
  --out associations --no-config
```

The second command reads the fitted tables and predictions with their stored hashes. See [quantitative association testing](regenie-qt.md) for test-panel requirements and [BGEN](regenie-bgen.md) for imputed step-2 markers.

## Inputs and safeguards

- Use an ascending chromosome order, with numeric autosomes 1–22 and at least two chromosomes. Provide a BED prefix with matching BIM and FAM, unique marker IDs and distinct, case-sensitive allele labels. `--allele-order last` counts the first BIM allele. `first` reverses the coding. Resolve unknown and monomorphic markers or markers completely predicted by the covariates before fitting.
- Use tables headed `FID IID` followed by named columns. Use `NA` for missing values. Omit both covariate arguments for intercept-only adjustment. Name a categorical subset with `--categorical`, using comma-separated columns. Supply a full-rank design and at least three distinct observed phenotype values.
- Complete samples enter folds in FAM order after exclusions. Inspect `folds.tsv` for original FAM rows, joined IDs and fold assignments. Use the same prefiltered roster for comparisons to an external analysis. Different missing-phenotype policies, sample order or block sizes can change predictions. A new model is required when changing the fitted design.
- Use `--rint true` to transform the phenotype by average ranks with the Blom correction before covariate adjustment. Leave it off for already transformed values. Each genotype column uses the called-sample mean for missing calls. Both the trait and the markers are residualized on the full covariate basis, including an intercept, and scaled using residual degrees of freedom.
- The default block size is 100 and the default fold count is five. The last fold receives the remainder. Blocks end at chromosome boundaries. Review `blocks.tsv` for one-based marker ranges and imputation totals.
- The implementation holds one marker block and the dense out-of-fold prediction matrix in memory. It solves the ridge system in sample space when predictors exceed the largest training set. The heap estimate is a safety check, and actual usage depends on sample metadata and covariates. For very large fits consider the [original low-memory adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) where installation is allowed.

**Exit 3 means skipped.** Restore the named missing files. The native fit does not launch or download an external engine. **Exit 2 means failed.** Check the reported panel, model options, sample selection, fold count and residual variance. Correct the cause and use a new directory. A failed fit publishes no model.

## Model and diagnostics

Each level uses h² values 0.01, 0.25, 0.5, 0.75 and 0.99. For each block the penalty is M(1−h²)/h² using the entire panel's marker count M. Predict held-out samples and standardize each assembled prediction column across the cohort using the sample SD. The second level repeats the fold fits with the stacked predictors and substitutes the number of predictor columns for M. Select the first minimum of the pooled mean squared error in `cv.tsv`. The fitted h² is a tuning choice. It does not estimate trait heritability.

Within each fold, sum the selected predictor contributions by chromosome. Subtract each chromosome's contribution from the total to obtain its leave-one-chromosome-out (LOCO) value. `predictions/p0.loco` stores six significant digits in sorted FID_IID order. Rows 1–23 include the full score wherever no marker was fitted on that chromosome. A chromosome 23 output row does not indicate that chromosome X markers entered the fit. The model records the Java implementation, REGENIE compatibility version, build, input settings and file hashes in `regenie-model.json`.

See the [method overview](https://rgcgithub.github.io/regenie/overview/), [ridge code](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Step1_Models.cpp) and [prediction writer](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Data.cpp). This command implements ordinary K-fold quantitative ridge prediction with the default grids. Binary step 1, gene tests, alternative priors, leave-one-out shortcuts, multiple traits in one fit and custom grids require other workflows.

## Study links

| Paper | Fit setting motivating this implementation |
| --- | --- |
| [P077](https://doi.org/10.1038/s41588-025-02397-7) | Version 2.2.4 generated chromosome-specific scores for valve-trait GWAS. |
| [P147](https://doi.org/10.1038/s41588-025-02370-4) | Two-step quantitative-mode testing of derived traits and baselines, with 3.2.2 in the software list. |
| [P152](https://doi.org/10.1038/s41588-024-01930-4) | Version 3.1.1 used observed array genotypes for step 1, followed by tests on separate platforms. |
| [R010](https://doi.org/10.1038/s41588-025-02355-3) | Version 3.2.5 used LOCO predictions for ancestry-specific additive analyses of metabolic traits. The paper's separate exome analysis used 3.1.1. |

[Validation results](regenie-qt-fit/RESULTS.json) include source passage hashes, using zero-based body paragraphs. The comparisons use synthetic data. Participant-level fits, ancestry selection, clinical measurements, imputation and every study-specific transformation remain outside this validation.

## Repeat the checks

The first two commands use Linux x86-64. Run only if downloads and execution are permitted. The first command checks the [pinned archives and executables](../../tools/literature/regenie_qt/releases.json) and creates controls from five releases. For the second, supply the matching unmodified 4.1.3 Linux executable in `REGENIE`. The additional controls have 337 samples, seven folds, reversed reference coding and one masked genotype in thirteen. Use original LF fixture bytes. If the required runtime is unavailable, skip control generation.

```sh
TOOLS=tools/literature/regenie_qt
python3 -B "$TOOLS/reference.py" controls
python3 -B "$TOOLS/fit_wide.py" --original "$REGENIE" --reference controls/wide
python3 -B "$TOOLS/fit_verify.py" --java java --jar "$JAR" --reference controls --report fit-check.json
python3 -B "$TOOLS/fit_wide.py" --java java --jar "$JAR" --reference controls/wide --report wide-check.json
```

For the 500-person example, all five releases produced identical LOCO and association files. The validator compares the Java output with 4.1.3, checking all 23,000 raw and rank-normalized predictions, then 1,990 ordered step-2 rows. The association checks allow 0.51 units of the sixth significant digit plus 1e−9. The second panel compares 15,502 more predictions for block sizes of 401 and 5, exercising sample-space solves at the first and second levels respectively. Each Java prediction matched the corresponding printed numeric value. Text formatting can differ.
