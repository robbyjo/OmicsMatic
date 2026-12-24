# Genetic parallel analysis for GWAS traits

For paired predictor comparisons using prepared S and V, see [conditional genetic regression](genetic-conditional.md).

Use `study-stats genetic-parallel` to compare a genetic correlation matrix with simulated matrices under a null of unrelated traits. Each simulated estimate carries sampling error. The full analysis allows errors in different entries to be correlated.

**Choose the spectrum before looking at the result.** For [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/), [Supplementary Figures 2 and 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM1_ESM.pdf#page=24) show full-covariance **factor** differences. Both plots point to three factors. PCA answers a different question. If the original matrices or R packages are unavailable, skip the affected analysis. Never substitute an identity sampling matrix, a diagonal of squared errors read from a figure or an available PCA count for the missing analysis.

## Prepare both matrices

Use the same standardized LDSC run, ancestry, chromosome partition, trait orientation and order throughout. Follow the [GenomicSEM workflow](GENOMICSEM_CATALOG_WORKFLOWS.md). From R, pass your trusted fitted object directly to the [export helper](../../tools/literature/genetic_parallel/export.R).

```r
source("tools/literature/genetic_parallel/export.R")
export_parallel(fit, "risk")
```

* `risk/S.tsv` starts with `trait` and 3–24 unique trait names. Use `S_Stand` with unit diagonal. Rows must match the column labels in order. Avoid colons, quotation marks, tabs, line breaks and surrounding spaces in trait names.
* `risk/V.tsv` starts with `pair` and the lower triangle labels in **column order including variances**. For A, B and C, the order is `A:A B:A C:A B:B C:B C:C`. Separate fields with tabs. Supply the full 6 × 6 sampling covariance in this example. Pair names are row:column on both axes. An unlabelled V in the R object is assumed to follow that order. Verify its provenance before export. Labels alone cannot detect a previous permutation.
* Both tables must be square, finite and symmetric. The relative symmetry tolerance is 10⁻¹² and the lower triangle is used. Observed diagonal entries may differ from one by at most 10⁻¹². Negative sampling variances fail. Check positive semidefiniteness and precision if V fails or small negative eigenvalues are clipped. The tolerance for these eigenvalues is 10⁻⁶ times the absolute leading eigenvalue, following MASS.

## Run the command

Replace `omicsmatic.jar` with the current executable and `RSCRIPT` with the absolute Rscript path. Use a fresh output directory each time. PCA runs entirely in Java. FA requires R with Matrix and psych. Install them where permitted with `install.packages(c("Matrix","psych"))` or use an approved existing installation. The command never installs software.

```sh
java -jar omicsmatic.jar study-stats genetic-parallel --method fa --rscript RSCRIPT --input risk/S.tsv --sampling risk/V.tsv --covariance full --audit true --out fa-full
java -jar omicsmatic.jar study-stats genetic-parallel --method pca --input risk/S.tsv --sampling risk/V.tsv --covariance full --audit true --out pca-full
java -jar omicsmatic.jar study-stats genetic-parallel --method fa --rscript RSCRIPT --input risk/S.tsv --sampling risk/V.tsv --covariance diagonal --audit true --out fa-diagonal
java -jar omicsmatic.jar study-stats genetic-parallel --method pca --input risk/S.tsv --sampling risk/V.tsv --covariance diagonal --audit true --out pca-diagonal
```

The examples use the defaults of 1,000 replicates, 0.95 quantile and seed 150519. Change them with `--replicates`, `--percentile` (a fraction strictly between 0 and 1) and `--seed` (positive integer). For FA, `--timeout` is in seconds and defaults to 3,600. With m = n(n+1)/2 packed entries, use 2–100,000 replicates and at most 300 million replicate × m² operations per invocation. Increase the number of draws and compare several seeds near a crossing.

## Interpret the files

**Check the exit code, console and WARNINGS.md first.** Exit 3 (SKIP3) means a required file or runtime was unavailable. Restore it or skip that analysis. Exit 2 (FAIL2) means the command failed. Correct matrix order, standardization, options or runtime errors and retry in a fresh folder. No analytical tables are accepted on failure. On success review any runtime messages and the following files.

* `eigenvalues.tsv` shows each observed eigenvalue, its rank-specific type-7 quantile under the null and the difference plotted by the authors. `simulated.tsv` contains all null spectra.
* `summary.tsv` gives the number before the first strictly negative difference, and separately the last rank with a strictly positive difference (zero if none). Review ties or a second crossing. If no difference is negative, the first count is `NA`. The [deposited R code](https://github.com/sanghyeonp/Park-Nature-Genetics-2024/blob/v1.0.0/multivariate_GWAS/3_prior_EFA/parallel_analysis/exc.parallel_analysis.R#L58-L209) then gives `Inf` for PCA or 1 for FA in `script_count`. These fallbacks provide no evidence for a model size.
* For FA, `smoothing.tsv` lists Frobenius changes from `Matrix::nearPD(corr=TRUE)`. Draw 0 is the observed matrix. Check large changes and inspect `runtime.log`. Each corrected matrix goes to `psych::fa` with one MINRES factor, SMC disabled and no rotation. The returned eigenvalues can be negative. Fit and assess candidate models separately using [exploratory factor analysis](factor-gwas.md).
* With `--audit true`, `normals.tsv` preserves the independent standard normals before transformation. FA also retains `triangles.tsv`, a numeric file without a header. Row one is the exact observed input to the R driver. Remaining rows are draws in simulation order. All columns use the order in V. Treat these files as study data.

The Java generator uses Java Random Gaussian draws and the symmetric square root of V. Each draw adds noise to the packed identity, including its diagonal. PCA keeps this noisy diagonal and computes ordinary symmetric eigenvalues. Diagonal sensitivity runs retain sampling variances and set sampling covariances to zero. Reusing the seed pairs draws across commands. The original script draws anew with MASS for each branch. These approaches specify the same Gaussian law with different random streams.

## What was verified

The [Furtjes genomicPCA example](https://github.com/AnnaFurtjes/genomicPCA/blob/87b3d2e3948d0fca43bd98116b7bbf6e43bf3253/Parallel_analysis.Rmd) provides actual standardized matrices for four behavioural traits. Its author reports one retained principal component. On this example the two PCA runs retained one component each. Both FA runs retained three factors. The [Park v1.0.0 numerical section](https://doi.org/10.5281/zenodo.13137680) gave the same four counts using its own sampling sequence. These are separate analyses of the same four-trait data. The reporting of three factors in P150 concerned seven different traits.

**Preserve exact inputs for FA.** Replaying the 1,000 full-covariance FA draws from `triangles.tsv` matched their spectra. Reconstructing inputs in R from the shared normals differed by at most 4.45 × 10⁻¹⁶ per input value, yet two fits changed by more than 10⁻⁶ and the largest eigenvalue change was about 0.515. The maximum shift in a rank cutoff was under 5.3 × 10⁻¹² here. Other matrices can behave differently. The [results and checksums](genetic-parallel/RESULTS.json) distinguish exact, reconstructed and independent draws.

For a validation run, obtain the [pinned example](https://raw.githubusercontent.com/AnnaFurtjes/genomicPCA/87b3d2e3948d0fca43bd98116b7bbf6e43bf3253/data/risk_taking_stand.RData). The [verifier](../../tools/literature/genetic_parallel/verify.py) checks its SHA-256 before reading it. Use R with Matrix, psych, MASS, matrixStats and gdata. Pass absolute executable paths. The output folder must be new.

```sh
python tools/literature/genetic_parallel/verify.py --java JAVA --rscript RSCRIPT --jar omicsmatic.jar --example risk_taking_stand.RData --out checked
```

The script exports the matrices, runs the four examples with explicit defaults, compares every spectrum and cutoff with [R](../../tools/literature/genetic_parallel/reference.R), and independently resamples using MASS. It checks missing matrices, missing R and invalid labels. The separate source comparison in the results used the numerical section of Park's driver, lines 58–209 in its deposited order, after loading the numerical packages and setting seed 39349817, 1,000 draws, p = 0.95, diagonal and FA branches enabled, one MINRES factor. It excluded the installation, plotting and study-file handling code.

## What is still missing for P150

The original unrounded `S_Stand`, `V_Stand` and random state for both cohorts were absent from the release and supplements checked. Obtain the matching files, original software versions and random-state provenance for historical replay. The [rounded seven-trait matrix](factor-gwas.md) is useful for exploratory fitting only. The paper reports overall KMO 0.73. [Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx) gives 0.723436 and the rounded matrix yields 0.722684. The text cites psych for adequacy while the [deposited KMO script](https://github.com/sanghyeonp/Park-Nature-Genetics-2024/blob/v1.0.0/multivariate_GWAS/3_prior_EFA/KMO/exc.compute_KMO.R) loads EFAtools. Keep these sources distinct. Neither a retention count nor a KMO value validates the confirmatory model or the multivariate GWAS.
