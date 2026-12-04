# Dreamlet single-cell models

Use `dreamlet` to total counts by sample and cell population, fit precision-weighted models, obtain model residuals, estimate variance fractions or combine study coefficients. Five catalog papers used dreamlet. The P092 validation uses public human intestinal chromatin accessibility counts. The RNA comparison uses the annotated human PBMC example distributed with muscat. [Paper roles](literature/variancepartition/SOURCE-ROLES.json) · [Original dreamlet workflow](https://diseaseneurogenomics.github.io/dreamlet/articles/dreamlet.html)

## Native Java operations

For raw **RNA** counts in the project's sparse TSV format, `single-cell --method pseudobulk` sums each feature within each biological sample and cell population. For the comparison, all annotated cells were retained using `--min-features 0 --min-counts 0 --min-cells 1`. The output includes the sums and the number of cells per observed group. A complete upstream `SingleCellExperiment` with sample metadata, cell counts and empty group combinations is available through the R-backed aggregate operation below.

Combine results for **one contrast at a time** with the native fixed-effect implementation. The TSV must have columns `study`, `ID`, `assay`, `logFC` and `t`. Within each feature and population, the command derives each standard error as `logFC/t`, weights the effects by inverse sampling variance and uses a two-sided normal test. Each contributing study must appear once per feature and assay. A singleton retains its own estimate and standard error. Missing, rounded-to-zero or sign-inconsistent inputs with an undefined standard error cause a visible error. Use unrounded study output where available.

```sh
java -jar omicsmatic.jar dreamlet --method meta --input study-effects.tsv --out new-meta
```

## Historical R workflows

Use a trusted RDS containing a `SingleCellExperiment` with a raw count assay, unique feature and cell IDs and cell-level sample and cluster annotations. Use `--sample-column`, `--cluster-column` and `--assay` to select nondefault names. Set factor levels in the input before fitting to choose the reference condition. Independent donors and repeated biopsies need distinguishable identifiers. Upstream normalization uses TMM. If a filtering threshold is omitted, the selected historical package supplies its own default.

```sh
java -jar omicsmatic.jar dreamlet --method aggregate --version 1.4.1 \
  --input cells.rds --out new-pseudobulk

java -jar omicsmatic.jar dreamlet --method model --version 0.99.6 \
  --input ileum.rds --formula '~ inflammation_status + (1|patient)' \
  --coefficient inflammation_statusadjInf --min-cells 3 --min-count 1 \
  --min-samples 6 --min-prop 0 --out new-peak-model

java -jar omicsmatic.jar dreamlet --method fractions --version 1.1.17 \
  --input cells.rds --formula '~ age + (1|donor)' --out new-fractions
```

The aggregate output contains `pseudobulk.rds` and a sample-by-assay cell-count table. Models retain the upstream fit RDS, per-assay details, a coefficient table and R session information. Versions 1.1.17 and 1.4.1 also export response and Pearson residuals. The upstream function uses the corresponding processed weights for the Pearson residuals. The P104 authors' code exports both types. Fraction models produce the original variance fractions and fit object. [Authors’ residual workflow](https://github.com/DiseaseNeuroGenomics/nps_ad/blob/71323f6bb1354888f4998bbd72b515d8253bd5f8/analysis/freeze2/preprocess/preprocess.Rmd) · [Upstream residual definitions](https://diseaseneurogenomics.github.io/dreamlet/reference/residuals-methods.html)

The authorized Linux host has isolated R libraries. Select the requested version before invoking the JAR. It is also possible to select R itself using `--rscript`. The historical package versions 1.1.17 and 1.4.1 have several revisions bearing the same version label. The qualification identifies the exact commits tested.

```sh
version=1.4.1
prefix="$HOME/.local/opt/omicsmatic/dreamlet"
bioc=""
if [ "$version" = 1.4.1 ]; then bioc="$prefix/bioc320:"; fi
export R_LIBS_USER="$prefix/$version:${bioc}$prefix/common:$HOME/.local/opt/omicsmatic/variancepartition/1.33.11:$HOME/.cache/omicsmatic/azimuth051-20261202/library"
export LD_LIBRARY_PATH="$prefix/gsl-ubuntu/usr/lib/x86_64-linux-gnu${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
```

## Warnings and required actions

- **Exit 3 means the model was skipped.** Install the selected version of dreamlet and its dependencies, set the R library path and check that `Rscript --vanilla -e 'library(dreamlet); packageVersion("dreamlet")'` succeeds. Read `WARNINGS.md` and `R.log`. Native fixed-effect pooling and TSV RNA aggregation can run without R.
- **Exit 2 means an input, model or output check failed.** Read the named stage log, check sample identifiers, replicate counts and factor levels, and retry in a new directory. Completed fits may also carry upstream warnings. Check `WARNINGS.md`, processing and fit details, and the retained fit before interpreting any coefficient. Populations have different numbers of usable samples and peaks.
- **Version 1.4.1 dependency.** A fixed-effect PBMC fit exceeded the R stack with variancePartition 1.36.1. Use the validated Bioconductor 3.20 combination of variancePartition 1.36.3, limma 3.62.2 and edgeR 4.4.2.
- **Coverage of the five papers.** The Crohn’s comparison uses chromosome 22 and a deterministic subset of the deposited cells. It does not estimate the whole-cohort discovery count. The original age- and sex-adjusted contrasts require the corresponding biopsy metadata. The cortical analysis needs controlled donor expression and bank-level estimates for a full replay. The published supplement contains already-pooled results. Bayesian mashr shrinkage, stacked cross-population contrasts, TWAS and cis-eQTL mapping remain separate operations. [Crohn’s study data](https://doi.org/10.5281/zenodo.21508422) · [Cortical study](https://doi.org/10.1038/s41586-025-09573-z)
- **Recovery and comparison.** The reference manifest gives the source, byte count, SHA-256, GCS generation and restore command for each input. The qualification records the count and model comparisons. [Reference recovery](literature/dreamlet/REFERENCE-GCS.json) · [Qualification](literature/dreamlet/QUALIFICATION.json)

To repeat the comparisons, restore the ten references in a fresh directory and run `bash /path/to/OmicsMatic/tools/literature/dreamlet/verify.sh /path/to/omicsmatic.jar`. The driver compares counts, both residual matrices, variance fractions, all differential table fields and all native pooled estimates. [Replay script](../tools/literature/dreamlet/verify.sh)
