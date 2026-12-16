# Four-parameter log-logistic fits for R002

[Fair et al., Nature Genetics](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387194/) modeled normalized gene expression and exon inclusion separately. The `drc fit` command runs [R drc](https://cran.r-project.org/package=drc) on complete numeric measurements. It follows the fitting and prediction calls in the authors’ [expression script](https://github.com/bfairkun/ChromatinSplicingQTLs/blob/8ccd94865dd673c15b2d4b32e335a57fc038abd9/code/scripts/FitSmallMoleculeModels.R#L326-L355) and [cassette exon script](https://github.com/bfairkun/ChromatinSplicingQTLs/blob/8ccd94865dd673c15b2d4b32e335a57fc038abd9/code/scripts/SmallMolecule_fitDoseResponseSplicing_AsCassetteExons.R#L59-L86).

## Warnings and required actions

- **Exit 3, SKIP3.** If installation is unavailable, skip the analysis. Otherwise restore the input, point `--rscript` to the Rscript executable and make the chosen drc version and dependencies available in that R environment. The command never installs packages.
- **Exit 2, FAIL2.** Check stderr for invalid options, measurements, an existing output directory or provider errors. A run with no usable fits fails. Review dose coverage and the first rejection. Retry with a new `--out`.
- **Exit 0 can include partial results.** Check `analysis-status.json`, `WARNINGS.md` when present, and every row of `curves.tsv`. Review rejected series, optimizer warnings, extrapolations and out-of-range PSI predictions before interpreting any estimates. The adapter records package diagnostics in `provider.log` and runtime information in `versions.txt`.
- **Source convention for PSI.** The released code uses fractional PSI yet sets a lower-limit parameter minimum of 0 and an upper-limit parameter maximum of **100**. The adapter preserves both constraints and flags predictions outside [0,1]. No clipping or rescaling occurs.

## Inputs and execution

Use a tab-separated file with a header, optionally gzip-compressed. Each row contains one measurement. Interleaving and replicate doses are supported. The adapter groups by the exact pair of `feature` and `response` and preserves observation order within each pair.

| Column | Required content |
| --- | --- |
| feature | Nonblank identifier without surrounding spaces or control characters |
| response | `log2cpm` for precomputed log2 counts per million or `psi` for exon inclusion |
| dose | Nonnegative finite value in nM, including zero when observed |
| value | Finite measurement in the stated units. PSI must be a fraction in [0,1] |

```sh
java -jar omicsmatic-0.4.1.jar drc fit --input measurements.tsv --rscript /path/to/Rscript --provider-version 3.0-1 --out fits
```

The article gives no drc version. The default, [3.0-1](https://cran.r-project.org/src/contrib/Archive/drc/), was the release available on CRAN at publication. The separately tested `--provider-version 4.0-0` postdates R002. A different installed release produces SKIP3. To use the older version, install its dependencies in an isolated R library and then install the [archived source](https://cran.r-project.org/src/contrib/Archive/drc/drc_3.0-1.tar.gz) into that library. The archive SHA-256 is `3ec01182895e8ec9b13bcdfed6a812800ad02d732634e4213802ff1b33b21d31`. Set `R_LIBS_USER` before launching Java. Rscript runs with `--vanilla`. The default timeout of 3,600 seconds applies to the entire input and can be changed with `--timeout`.

## Estimates and limits

Each fit uses [LL.4](https://rdrr.io/cran/drc/man/LL.4.html) with the ordinary mean objective. The adapter passes no bounds for log2 CPM. It checks for at least five measurements at four or more distinct doses and a varying response. It rejects singular or unsuccessful fits that return errors, fail convergence checks or yield invalid estimates or standard errors. A diagnostic row records each rejection. Successful curves yield both tables below.

- `coefficients.tsv` reports steepness, lower limit, upper limit and ED50 with model standard errors.
- `predictions.tsv` reports fitted mean responses at the study's three evaluation points (0, 100 and 3160 nM), standard errors returned by `predict(..., se.fit=TRUE)`, and whether each prediction lies beyond the observed dose range.

These are modeled responses in the original units. The command does not compute expression normalization, PSI from counts, changes from baseline, FDR or biological classifications.

## Numerical comparison

[verify.py](drc/verify.py) checks the two authors’ raw R file hashes at commit `8ccd94865dd673c15b2d4b32e335a57fc038abd9` before evaluating the original model, summary and prediction calls on synthetic data. Put both files named above, with original bytes, in `scripts`. Use Python 3.11 or later. Prepare the historical and current drc releases in separate R library folders. The verifier also makes the dependencies in the current library available to the historical installation.

```sh
python -B docs/literature/drc/verify.py --java /path/to/java --jar /path/to/omicsmatic-0.4.1.jar --rscript /path/to/Rscript --historical old-library --current current-library --source scripts --work fresh-directory --receipt comparison.json
```

The comparison checks 28 estimates and standard errors per release across two complete series, two explicit rejections, an unavailable version, invalid PSI and a run with no usable fits. These synthetic checks assess the fitting stage only. No study observations or clinical recommendations are produced.
