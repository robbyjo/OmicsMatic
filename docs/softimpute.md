# SoftImpute phenotype matrix completion

The `softimpute` command estimates missing numeric traits from a participant-by-trait matrix. It includes the published depression-study ALS workflow, two general R fitting modes, and a native Java implementation of iterative soft-thresholded SVD. The original workflows use CRAN softImpute 1.4-3. The papers leave their installed package editions unspecified. [CRAN package and manual](https://cran.r-project.org/package=softImpute) · [Method authors’ vignette](https://cran.r-project.org/web/packages/softImpute/vignettes/softImpute.html)

## Input and installation

Use a UTF-8 CSV file with a header, unique participant IDs, unique trait names, and empty cells for missing traits. Use finite numeric values for observations. Supply at least two traits and two participants. Each command writes to a new output directory.

Java can fit a fixed-penalty dense SVD directly:

```powershell
java -jar build/cli/omicsmatic-0.4.1.jar softimpute --profile svd-java --input phenotypes.csv --id-column ID --rank 4 --lambdas 5 --standardize true --out svd-fit
```

For the original R workflows, install R with its Matrix package. A private installer verifies the CRAN archive checksum and installed namespace. The pinned Windows binary was built under R 4.6.2 and passed these comparisons using R 4.6.1. Linux builds from source. On Windows, `--source` selects a source build with Rtools. An existing softImpute 1.4-3 installation is also supported.

```powershell
python tools/literature/install_softimpute.py --rscript Rscript --library private/softimpute --report private/softimpute-report --allow-install
```

## Choose the fit that matches the analysis

| Profile | Procedure |
| --- | --- |
| `mdd` | Runs the unmodified MIT-licensed study wrapper after column centering and sample-SD scaling. Defaults to seed 1234, ten folds, 100 penalties, adaptive warm starts and the original final refit. |
| `cv` | Assigns each observed cell to one reproducible fold. Scores the supplied penalties by pooled held-out MSE, selects the first minimum, then refits the full matrix. Supports ALS and SVD. |
| `fixed` | Fits the original R solver at one supplied penalty. Defaults to ALS, maximum rank two, tolerance 0.00001 and 100 iterations. |
| `svd-java` | Fits a single dense soft-thresholded SVD in Java. Missing entries start at zero and are updated from the rank-limited reconstruction. The relative squared change in the fitted matrix controls convergence. |

**Depression phenome study.** The authors fit 217 traits and used the imputed LifetimeMDD values in GWAS. Their wrapper constructs a decreasing penalty path, carries fitted factors into the next penalty, and raises the rank limit as positive factors enter. Its tuning loss averages differences over all originally observed cells, including unchanged training cells. The original wrapper and its license ship in the JAR. [Paper](https://doi.org/10.1038/s41588-023-01559-9) · [Study wrapper, Andy Dahl, 2022](https://github.com/andywdahl/mdd-impute/blob/ade2a977ffc27aa0257b68c6470f0a4efe8a0d7d/run_softimpute/my_softImpute.R)

```powershell
java -jar build/cli/omicsmatic-0.4.1.jar softimpute --profile mdd --input phenotypes.csv --id-column ID --rscript Rscript --library private/softimpute --out mdd-fit
```

For an outer accuracy experiment add `--mask-mode copy --mask-fraction 0.05` or `--mask-mode random --mask-fraction 0.05`. Both use traits with more than 1% missingness. Copy masking transfers missingness patterns in batches of 100 participants. A batch can overshoot the requested fraction. The output reports the actual withheld cells, their truths, predictions and trait-specific errors. These outcomes are independent of the inner tuning losses. The published code ran a sequence of fractions using one advancing random stream. Each CLI invocation runs one fraction from the supplied seed. [Study masking experiment](https://github.com/andywdahl/mdd-impute/blob/ade2a977ffc27aa0257b68c6470f0a4efe8a0d7d/run_softimpute/run.R)

**AutoComplete and LTPI studies.** The former used SoftImpute as a comparator, tuned with five folds and reported lambda 108. The latter selected lambda by tenfold held-out MSE. Set the fold count, seed, penalty grid, scaling and rank for your own matrix. The grid below is an explicit example. The studies do not publish complete fold assignments and grids in their cited methods. [AutoComplete paper](https://doi.org/10.1038/s41588-023-01558-w) · [LTPI paper](https://doi.org/10.1038/s41588-025-02370-4)

```powershell
java -jar build/cli/omicsmatic-0.4.1.jar softimpute --profile cv --input phenotypes.csv --id-column ID --folds 5 --lambdas 0.5,2,8,108 --rank 3 --rscript Rscript --library private/softimpute --out fivefold-fit
```

Change `--folds` to 10 for tenfold tuning. To apply a prespecified penalty, use `--profile fixed --lambdas 108`. The default `--standardize false` retains input units. In `cv` mode, `--standardize true` estimates centers and standard deviations using only the training cells in each fold and records them in `fold-scale.csv`. It scores held-out predictions in the original units. The selected model is then fit using the full matrix and produces standardized output.

## Results and required actions

- **Check the scale before GWAS.** `results/completed.csv` preserves observed values on the analysis scale. The `mdd` profile works in standardized units. To restore input units multiply each value by its trait’s `scale.csv` standard deviation, then add its center.
- **Inspect fit quality and rank.** `fit.csv` reports the selected penalty, fitted positive rank and filled cells. `participants.csv`, `singular-values.csv` and `traits.csv` contain U, D and V. Factor signs may differ between SVD implementations. Use the reconstruction U D Vᵀ when comparing fits. Native runs also record their iteration count and final relative change. Read upstream warnings for rank reductions or convergence issues.
- **Inspect held-out denominators.** For `cv`, `folds.csv` names every held-out cell, `fold-loss.csv` gives counts and sums of squared errors, and `cv.csv` gives MSE by penalty. The `mdd` curve preserves the study wrapper’s distinct loss definition. When an outer mask is requested, `heldout.csv` and `heldout-metrics.csv` report those evaluations separately. Sparse or constant held-out traits may have undefined squared correlation.
- **Exit 3 means the R analysis was skipped.** Read `WARNINGS.md`, install the pinned package where permitted, and supply the correct `--rscript` and `--library`. Exit 2 records an input, fitting or publication failure. Inspect the diagnostic and `external.log` when present, then use a new output directory after correcting the cause.

The comparisons use the previously archived public simulated biobank. The private UK Biobank and EHR analyses, downstream GWAS and paper-specific association findings remain outside this validation. [Numerical comparisons](literature/softimpute/QUALIFICATION.json) · [Three paper-specific records](literature/softimpute/SOURCE-ROLES.json) · [Simulated dataset recovery](literature/autocomplete/REFERENCE-GCS.json)
