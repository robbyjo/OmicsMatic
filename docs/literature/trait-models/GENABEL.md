# GenABEL for quantitative traits

Use `genabel polygenic` for a native Gaussian model with fixed covariates and additive relatedness. Use `genabel polygenic-original` when you need the archived R optimizer or its complete R object. Use `genabel rntransform` for inverse-normal scores from measured traits or residuals. Both native operations run without R.

**Check fitted heritability and read `WARNINGS.md` before using any residual.** On the public skin benchmark, fitting all the technical effects drove the native estimate to the upper bound in 16 of 16 models. The original optimizer reached that bound in four. The methods agreed closely under the reduced design. The cause and implications are described below.

## Run one trait

Prepare a tab-separated phenotype file with a unique `id` in the first column. Use numeric traits and `NA` for missing values. Name every covariate and flag numeric category labels as factors. Both models include an intercept and fit complete observations. Each output directory must be new.

Provide **raw kinship** Φ with `id` as its first column and matching sample IDs across the top. GenABEL uses 2Φ internally. For an outbred person, Φ on the diagonal is 0.5. Between monozygotic twins use 0.5 and between full siblings or dizygotic twins use 0.25. Use an explicit matrix for monozygotic twins. The native model can alternatively build relationships from `--pedigree` with columns `id`, `sire`, `dam` and 0 for an unknown parent. For a packed GenABEL IBS matrix, specify `--kinship-format genabel-lower` to mirror the lower triangle before sample alignment.

```sh
java -jar "$JAR" genabel polygenic --phenotypes traits.tsv --trait methylation \
  --covariates age,bmi,chip,position --factors chip,position --kinship phi.tsv \
  --write-inverse true --out native
java -jar "$JAR" genabel polygenic-original --phenotypes traits.tsv --trait methylation \
  --covariates age,bmi,chip,position --factors chip,position --kinship phi.tsv \
  --rscript "$RSCRIPT" --r-library "$LIB" --write-inverse true --out original
java -jar "$JAR" genabel rntransform --phenotypes original/residuals.tsv \
  --trait residualY,pgresidualY,grresidualY --out ranks
```

Inspect `fit.tsv`, `fixed-effects.tsv`, `residuals.tsv` and the optional inverse covariance in `inverse.tsv`. The R adapter also writes `polygenic.rds`, `runtime.tsv` and `upstream.log`. The rows of `residuals.tsv` retain phenotype order. Choose the field that matches the study question.

| Field | Quantity |
| --- | --- |
| `residualY` | Observed trait minus the fitted fixed effects |
| `pgresidualY` | Residual after subtracting the predicted additive genetic effect as well |
| `grresidualY` | GRAMMAR+ residual obtained by transforming and scaling the fixed-effect residual |

The Java [numeric rank transform](https://github.com/cran/GenABEL/blob/1.8-0/R/rntransform.R) standardizes observed values, assigns average ranks to ties and evaluates the inverse standard normal CDF at (rank − 0.5) / maximum assigned rank. Tied maxima change the denominator. `rank-normal.tsv` preserves missing observations, sample order and requested trait order. Supply a single row per person. Average repeated quantitative measurements first if following R036.

## Warnings and recovery

- **Skipped, exit 3.** Restore any missing table, compatible R interpreter or package library. If installation is unavailable, leave the original analysis skipped. For an unidentifiable native model, inspect relatedness, complete observations, trait variance and the rank of the fixed effects. Use `--fix-h2` only for an explicitly conditional fit.
- **Failed, exit 2.** Check sample IDs, kinship symmetry, factor names and the [0, 1] range for fixed h². Constant and binary traits fail the original rank transform. Supply a quantitative trait with at least three observed levels. Correct the input and run again in a new directory.
- **Completed with warnings.** Inspect `analysis-status.json` and `WARNINGS.md`. The eigenvalue method floors eigenvalues of 2Φ at 10⁻⁸. An optimum near zero or one deserves investigation. At fixed zero the GRAMMAR+ scale is undefined. The skin control returned numerical zeros in R and NaN in Java. Do not interpret either as evidence of a null biological effect.

## What the two papers establish

[Shore et al., AJHG (P219)](https://doi.org/10.1016/j.ajhg.2024.07.010) adjusted rank-normalized methylation for age, BMI, array chip, position and pedigree relatedness. The authors then transformed residuals, adjusted for methylation principal components and transformed again. The article prints GenABEL version `1.851` and does not identify the exact function, residual field or transform. The [CRAN archive](https://cran.r-project.org/src/contrib/Archive/GenABEL/) provides 1.8-0, used here as the comparator. The [controlled study inputs](https://ega-archive.org/datasets/EGAD00010002671) for the 414 profiles and 394 genotyped people were unavailable. Public [association summaries](https://epicmeqtl.kcl.ac.uk/) cannot recover the individual models.

The earlier [GSE90124 skin dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90124) provides 450,531 probes for 322 women, including 25 monozygotic and 63 dizygotic pairs. We selected six probes named by P219 and every 50,000th probe starting with the first. The deposited beta values use different preprocessing. We checked three passes of 10-SD outlier removal and used (average rank − 0.5) / n for the input scores. All 16 probes retained all 322 observations. The model comparisons cover this earlier dataset and stop before the methylation PC and association stages.

The 40 fits included a full and reduced model per probe, six named probes at fixed h² of 0.4 and two additional controls. The adapter reproduced all three R residuals across 38,640 fields within 5.2 × 10⁻¹⁵. On the age and BMI models, maximum absolute h² disagreement between native and R was below 5 × 10⁻⁸. In the full model, the 58 fixed-effect columns span all 25 monozygotic within-pair contrasts. As h² approaches one the design can explain those contrasts while the modeled residual variance in those directions collapses. Independent likelihood profiling favored the upper bound for all 16 probes. The [original R optimizer](https://github.com/cran/GenABEL/blob/1.8-0/R/polygenic.R) stopped at the upper bound in four, the lower bound in two and interior solutions in ten. Treat the full-model estimates as sensitive to the design and optimizer.

[Hofmeister et al., Nature (R036)](https://doi.org/10.1038/s41586-025-09357-5) averaged each quantitative trait across visits before applying `rntransform`. The replication analysis also transformed birth weight and the 0/1/2 codes for relative height and size at age ten. The study does not specify the GenABEL release. We checked the operation order using 234 repeated measurements in [nlme’s Oxboys data](https://stat.ethz.ch/R-manual/R-devel/library/nlme/html/Oxboys.html), averaging nine observed heights per person. We separately checked a synthetic three-level example with a tied maximum and a missing value. These checks do not reproduce UK Biobank associations or parent-of-origin effects.

Against direct GenABEL 1.8-0, the native transform matched all 26 mean heights, all eight observed ordinal scores, 5,152 measured skin values and 966 residual scores exactly. The three-level control retained its missing observation. An additional eight-row control matched 22 finite scores and 26 missing values across six columns. In five Australian twin models, all 301,905 numeric fields per comparator passed the tolerance and missingness checks, including 243 GRAMMAR+ fields undefined in both implementations at fixed zero.

## Repeat the checks

Use Linux, Java 21, Python 3.11 or newer with assertions enabled, NumPy and SciPy. The tested environment used Python 3.12, NumPy 1.26.4, SciPy 1.15.3, R 4.0.5, MASS, nlme 3.1-159, GenABEL 1.8-0 and GenABEL.data 1.0.0. Choose the R executable that built the package. Using another R version can cause a shared-library loading error. If permitted, install from the pinned [source archives](../../../tools/literature/genabel_original_install.py) into a new private library using compatible C, C++ and Fortran compilers.

```sh
umask 077
RBIN=/path/to/compatible/R/bin
RSCRIPT="$RBIN/Rscript"
LIB=/path/to/private/R-library
python3 -B tools/literature/genabel_original_install.py --r "$RBIN/R" --library "$LIB" --system-compiler
```

Download the [GEO series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE90nnn/GSE90124/matrix/GSE90124_series_matrix.txt.gz) and the [pinned OpenMx twinData file](https://raw.githubusercontent.com/cran/OpenMx/a5510262fc03d20607c32b04a3a84d9623bcad59/data/twinData.rda). Keep individual-level inputs and outputs private. Run from the repository root with the same JAR for every stage. Use absolute paths and a fresh working directory.

```sh
set -eu
umask 077
JAR=/path/to/omicsmatic.jar
WORK=/path/to/private/new-study
GEO=/path/to/GSE90124_series_matrix.txt.gz
TWIN=/path/to/twinData.rda
echo "cb40d0b55a9e66d63a1160dda1f8bdbada12f309ef0c8ff0322ca128cba155cb  $GEO" | sha256sum -c -
echo "30fd956b1614e62ace5d64b79b5e0142a2bfe9cf3ce404d166d199f3e4c466ac  $TWIN" | sha256sum -c -
python3 -B tools/literature/genabel_p219_prepare.py "$GEO" "$WORK"
for route in stock blocks adapter native
do
  python3 -B tools/literature/genabel_p219_models.py "$route" "$WORK" \
    --jar "$JAR" --rscript "$RSCRIPT" --r-library "$LIB"
done
python3 -B tools/literature/trait_models/genabel_check.py --study "$WORK" \
  --jar "$JAR" --rscript "$RSCRIPT" --r-library "$LIB" --twin-data "$TWIN" --out "$WORK/checks"
```

Read `checks/comparison.json` for the overall comparison, `P219-SKIN-RESULTS.json` for individual fits and `P219-SKIN-PROFILE.json` for likelihood checks at each returned h². The [comparison script](../../../tools/literature/trait_models/genabel_check.py) also exercises six GenABEL course examples, five [Australian twin](https://rdrr.io/cran/OpenMx/man/twinData.html) fits against original R and independent twin-block calculations, and the rank transformation. Twelve negative controls check the exit code, warning and absence of result tables. Case-level outputs may contain participant identifiers or measurements.
