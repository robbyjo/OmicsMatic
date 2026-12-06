# MAPS chromatin contact calling

Use the MAPS commands to prepare FEATHER contacts for regression, fit the original chromosome-specific model, call interactions from fitted AND/XOR tables, or format existing MAPS peaks as BEDPE. AND pairs have two anchored bins. XOR pairs have one. The implementation follows the HuMingLab revision `0dfac91b74f465f49b130ef3007de1857d62ba66`. [Original MAPS source](https://github.com/HuMingLab/MAPS/tree/0dfac91b74f465f49b130ef3007de1857d62ba66)

## Prepare contact tables

```sh
java -jar omicsmatic.jar maps prepare --dataset sample --bin-size 10000 --autosomes 22 \
  --sex-chroms X --range 1000000 --peaks anchors.narrowPeak --features genomic_features.tsv \
  --long-dir feather --short-dir feather --out prepared
```

Supply per-chromosome `sample.chr1.long.intra.bedpe` and `sample.chr1.shrt.vip.bed` files for each selected chromosome. The features file has six headerless columns for chromosome, start, end, effective length, GC fraction and mappability. The peak file supplies chromosome, start and end in its first three columns. Match the genome assembly, restriction enzyme and bin size used for those inputs. A 2-kb study using a 2-Mb maximum range requires `--bin-size 2000 --range 2000000`. The default range is 1,000,000 bp. Set `--sex-chroms` to `none` (default), `X`, `Y` or `XY`.

The native output includes `sample.maps.qc` and the `reg_raw.chrN.sample.10k.and` and `.xor` covariate tables. Preprocessing groups contact midpoints, counts pairs by anchor class, and joins effective length, GC, mappability and short-read coverage for modeling. It tracks eligible read counts in QC before the feature join. For the original Python implementation use `prepare-original` with the same inputs and `--python /path/to/python`. The supplied Python needs pandas and NumPy.

## Fit the original model

```sh
java -jar omicsmatic.jar maps fit-call-original --reg-dir prepared --dataset sample.10k \
  --bin-size 10000 --autosomes 22 --sex-chroms X --rscript /path/to/Rscript --out fitted
```

Use the dataset identifier as it appears in the regression-table filename, including its resolution suffix. The original R program fits twice per chromosome and anchor class, excludes distance-one bins, and refits after omitting high-significance observations. The default positive-Poisson model uses VGAM. The optional negative-binomial model uses MASS. Formatting uses data.table. Outputs include both sets of fitted values and adjusted probabilities, `fits.tsv`, and, when interactions pass, the original peaks, summary and 14-column BEDPE. Adjusted FDR is calculated within a fitted chromosome and class. The Bonferroni multiplier uses the total number of tested AND/XOR rows. [Original model and caller](https://github.com/HuMingLab/MAPS/blob/0dfac91b74f465f49b130ef3007de1857d62ba66/bin/MAPS/MAPS_regression_and_peak_caller.r)

**Filter handling depends on the original R argument count.** To supply a headered `chr bin` exclusion file with the default positive-Poisson model, pass `--filter FILE` and omit `--model`. With an explicit model the upstream six-argument program ignores the filter and OmicsMatic records a warning. The five-argument original can fail when a filter and sex chromosomes are combined. Its exclusion test uses chromosome and bin membership separately. Consult the runtime log and the recorded arguments when comparing a study’s filtering.

## Call or format peaks

```sh
java -jar omicsmatic.jar maps call-peaks --fits fitted/fits.tsv --bin-size 10000 --out calls
java -jar omicsmatic.jar maps format-peaks --peaks calls/peaks.tsv --bin-size 10000 --out formatted
```

The fit manifest has a tab-separated header `chromosome`, `set`, `path`. Give one AND and one XOR fit per chromosome. Relative file paths resolve against the manifest’s directory. Native calling returns `peaks.tsv`, `summary.tsv` and `sig3Dinteractions.bedpe` when the original thresholds and clustering conditions are satisfied. The caller requires count ≥ 12, observed/expected ≥ 2 and −log10(FDR) > 2. The 15-kb neighborhood applies to both anchors. Formatting keeps singletons with FDR < 0.0001, counts every tied summit and reports both anchor intervals at the supplied bin size. For the original R formatter choose `format-peaks-original` and supply `--rscript`. [Original formatter](https://github.com/HuMingLab/MAPS/blob/0dfac91b74f465f49b130ef3007de1857d62ba66/bin/MAPS/MAPS_peak_formatting.r)

## Warnings and recovery

- **SKIP3** identifies a missing file or runtime. Supply the exact path or install the indicated Python or R packages in an environment permitted by your operating system. Select it with `--python` / `MAPS_PYTHON` or `--rscript` / `MAPS_RSCRIPT`. The analysis can be retried in a new output directory.
- **FAIL2** identifies an invalid input, failed fit or unusable output. Read `WARNINGS.md` and the stage’s stdout/stderr. Check chromosome selection and anchor coverage, the feature resolution, both fitted classes, and any model-specific convergence message. An all-singleton candidate set can fail in the original classifier.
- **No significant contacts** is recorded explicitly. Original fitting retains completed regression tables when it reports zero qualifying candidates. Check the assay and fitted table distributions before interpreting the absence of a final BEDPE.
- Each completed analysis directory includes `analysis-status.json` and `manifest.yaml`, with checksums for its scientific inputs and products. Use a new directory for each run. An upstream operation can also take a positive `--timeout-seconds`.
