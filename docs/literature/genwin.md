# GenWin spline boundaries and window statistics

[P171, Genomic selective-sweeping analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447107/) used GenWin to normalize statistics and find region boundaries in tetraploid wheat. The paper's 500 kb windows and 50 kb steps belong to the preceding VCFtools and XPCLR calculations. The paper does not specify GenWin's grid spacing or spline method. The defaults here follow [GenWin 1.0](https://cran.r-project.org/package=GenWin).

## Commands

```sh
java -jar omicsmatic.jar genwin fit --input track.tsv --rscript Rscript --out fitted
java -jar omicsmatic.jar genwin summarize --input track.tsv --breaks fitted/breaks.tsv --out summarized
```

Supply a tab-separated track containing one chromosome and one score series. The columns are `position` and `score`. Coordinates must be finite, nonnegative and strictly increasing. Use consistent coordinate units, and document how a position represents each interval if starting from windowed scores. Supply at least two rows. The command rejects missing and nonfinite scores.

* `fit` calls GenWin 1.0 and pspline in R. Supply an Rscript executable with both packages available. The default `--smoothness 100` is the spacing of the evaluation grid in position units. Use a positive integer that keeps the grid within ten million intervals. `--method 3` is the default spline method. Method 4 is also supported. Override `--timeout 600` in seconds for long fits.
* `summarize` uses only Java. Its break table has a `position` header followed by at least two increasing, nonnegative inflections. This command can reuse a fit or accept independently supplied breakpoints. The command preserves the supplied coordinates.

Both modes write `track.tsv` and `windows.tsv`. The R fit also writes `breaks.tsv`, `provider.tsv` with the package results, `versions.txt`, `fit.R`, `provider.log` and `warnings.txt`. The Java window table reports start and stop coordinates, observed count, average score and standardized statistic. The column name `SNPcount` follows GenWin and counts input records even for a track of summary statistics.

By default the center is the entire input track's mean and the variance is its sample variance with denominator n − 1. To use external moments, specify `--mean` and/or `--variance`. The variance must be positive. For a window containing k observations, Wstat equals the window mean minus the chosen center, divided by the square root of the chosen variance divided by k.

**Review warnings before interpreting results.** Both ends of each window are inclusive. An observation exactly on a break contributes to both adjacent windows. Avoid adding their counts to estimate unique observations. Empty windows retain NaN for the mean and Wstat. Check terminal windows if inflections fall beyond the observed range. Review `WARNINGS.md` when present and the R fit's `warnings.txt`.

**SKIP3** means restore the input, check the Rscript path, or install GenWin 1.0 and pspline in the selected R library. **FAIL2** means inspect the diagnostic for ordering, invalid variance, grid size or too few inflections. Correct the input or fit settings and retry with a new output directory.

## Reference comparison

```sh
python docs/literature/genwin/verify.py --java JAVA_EXE --jar JAR_PATH --rscript RSCRIPT_EXE --work NEW_DIR --receipt NEW.json
```

Use Python 3.11 or later with paths to Java, the executable JAR and Rscript. The verifier loads the first 950 chromosome 6 observations from GenWin's bundled maize example. It compares breakpoints and all five columns of both commands with independent upstream calls. The default fit and method 3 with spacing 10,000 each give 27 inflections but place them differently. The coarser fit has two empty windows. Tests also cover custom population moments, method 4, observations on shared boundaries, missing providers and invalid data. The reference run used R 4.6.1, GenWin 1.0 and pspline 1.0.21.

**Scope.** The maize fixture checks software behavior. The full P171 wheat input tracks and exact GenWin settings were unavailable for this comparison. The package test does not reproduce the authors' wheat regions or infer which regions were selected.
