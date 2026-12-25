# Empirical null adjustment and methylation smoking scores

Two independent Java commands support six [catalog observations](catalog-20261225-r6/tool-uses.tsv) across three papers. The commands use local files. Neither requires an R installation.

**Check `WARNINGS.md` and `analysis-status.json` before using the results.** An unavailable input or unusable analysis returns `SKIP3` (exit 3). Restore the indicated prerequisite and retry in a new directory. Invalid rows, options or reference checksums return `FAIL2` (exit 2). A successful run can still have coverage or interpretation warnings.

## Calculate SSc with EpiSmokEr

[P173](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739919/) used a methylation smoking score as an adjustment covariate. Supply normalized whole-blood beta values in a tab-separated file with header `CpG` and one unique column per sample. Values must be in [0, 1] or `NA`. Obtain the original [Illig_data.tsv](https://raw.githubusercontent.com/sailalithabollepalli/EpiSmokEr/54291eadbc6ee3c514f54bf82621bf82efa096f5/inst/extdata/Illig_data.tsv) from the [EpiSmokEr source](https://github.com/sailalithabollepalli/EpiSmokEr/tree/54291eadbc6ee3c514f54bf82621bf82efa096f5). Keep its original bytes and line endings. Its SHA-256 is `69cf8bfc5e73cc531b0e18cb45c832eb2e2c564ab581ba5bf842abfbc1c84760`.

```sh
java -jar omicsmatic.jar epismoker --beta normalized.tsv --reference Illig_data.tsv --out scores
```

Read `scores.tsv` alongside `coverage.tsv`. For each matched probe, subtract its reference median beta for never-smokers from the sample beta. Reverse that difference if the reference effect is negative. Multiply by the probe weight and sum these contributions to obtain the continuous SSc. An absent probe contributes nothing and the other weights stay unchanged. A missing measurement at a matched probe makes that sample's result unavailable. Check every omitted probe before comparing samples or cohorts. No overlap skips the analysis. The Java command accepts a single sample or a single matched probe as a matrix extension. It does not classify smoking status, normalize arrays or fit OSCA. The paper does not specify its EpiSmokEr release. The reference controls use version 0.1.0.

## Fit bacon or apply a supplied correction

[P173's script](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/08_BACON_analysis.R) fits the six traits independently after adjustment for 20 methylation PCs. [P238](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339621/) compared inflation between two association methods. [R024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/) benchmarked corrections using simulated and real traits. Only P173 identifies bacon 1.18.0. The command covers the empirical null operation. The P238 and R024 experiments have not been rerun.

Use one vector per invocation. A TSV must have columns `id b se` in that order, or `id z` for signed test statistics. Separate columns with tabs. Supply unique IDs, finite values and strictly positive standard errors. The P173 option reads the raw `Probe`, `b` and `se` columns from the authors' CSV. Existing corrected columns and gene annotations do not affect fitting. Both commands accept gzip input.

```sh
java -jar omicsmatic.jar bacon --input stats.tsv --seed 173 --out fitted
java -jar omicsmatic.jar bacon --input Hannah_Smith_Glucose_OSCA_EWAS_20methPCs.csv --format p173 --seed 173 --out glucose
java -jar omicsmatic.jar bacon --input stats.tsv --bias 0.15 --inflation 1.2 --out replay
```

The last command illustrates a fixed correction. Replace both values with your own validated estimates. Supplying either requires both and disables all fitting options. With `--exclude-na true`, incomplete observations are omitted from fitting and retained with NA outputs. The default rejects missing values.

* `fit.tsv` records the mode, estimated or supplied bias and inflation, total rows, complete rows and strict hit count.
* `trace.tsv` contains each iteration's three weights, means and standard deviations, including burn-in. Check stability across multiple seeds. The default seed is 1. The study script supplies no seed.
* `adjusted.tsv` uses `z = b / se`, `z_INF = (z - bias) / inflation`, `beta_INF = b - se * bias`, and `se_INF = se * inflation`. The two-sided probability uses the normal lower tail at `-abs(z_INF)` times two. Hits require `P_INF < threshold`. Choose a study-appropriate `--threshold`. The P173 default is 3.6e-8. With z-only data, corrected effects and standard errors are unavailable.

The three-normal Gibbs sampler uses the [bacon 1.18.0 defaults](https://bioconductor.org/packages/3.12/bioc/src/contrib/bacon_1.18.0.tar.gz). It initializes from the untrimmed median and MAD, uses `--level 0.05` for starting values and averages the null mean and scale after `--burnin 2000` of `--iterations 5000`. Binning uses the open interval between type-7 quantiles at 0.001 and 0.999 (`--trim 0.999`), 1,000 equal-width bins and multinomial allocation. `--bins none` uses all complete statistics in input order with weighted random assignment. Trimming affects only the fit. All complete rows receive corrections. The random stream targets R 4.6.1 on Windows x64, including extended precision in the remaining probability calculation. Other R releases, platforms or rounding can change a stochastic trajectory. Custom priors, multiple concurrent columns and downstream meta-analysis are outside this command.

## Verify the results

The [validation record](ewas/RESULTS.json) separates three checks.

1. The original R functions and the Java commands processed the same inputs. The two synthetic samplers matched across all 45,900 trace values. Three SSc controls covered 12 samples, including the original six-sample example, all 187 sites, missing sites and a missing measurement. The maximum absolute difference among available scores was below 8e-15. No P173 participant methylation data were used.
2. For the [six deposited P173 EWAS tables](https://doi.org/10.5281/zenodo.13998835), the fixed replay recovers bias as the median of `(b - beta_INF) / se` and inflation as the median of `se_INF / se`. This checks arithmetic and row identity against existing corrected values. Each of 752,722 probes per trait is included, even when gene annotations are absent.
3. The independent fits read raw effects and standard errors. Each starts from seed 173. The comparison below counts probe–trait pairs, so one probe can occur under multiple traits. Differences from the authors' published calls remain visible.

| Trait | Published | Fixed replay | Fresh R | Fresh Java | Published only | Fresh only |
|---|---:|---:|---:|---:|---:|---:|
| Glucose | 206 | 206 | 206 | 206 | 0 | 0 |
| HDL cholesterol | 4390 | 4390 | 4386 | 4386 | 4 | 0 |
| Total cholesterol | 877 | 877 | 875 | 875 | 2 | 0 |
| BMI | 3710 | 3710 | 3653 | 3653 | 57 | 0 |
| body fat | 4003 | 4003 | 4020 | 4020 | 0 | 17 |
| Waist-to-hip ratio | 1421 | 1421 | 1405 | 1405 | 16 | 0 |
| **Total** | **14,607** | **14,607** | **14,545** | **14,545** | **79** | **17** |

Fixed replay matched all 14,607 published calls. The fresh runs shared 14,528 calls with the published results. Across the 270,000 trace values from the six fresh fits, the maximum absolute difference between Java and R was below 9e-16.

**Use the published calls for claims about the paper.** The new seed gives a reproducible sensitivity check. This comparison starts after the cohort analysis and cannot validate the original methylation preprocessing, participant selection, covariate matrix or association tests.

### Reproduce on a Windows x64 workstation

Build `executableJar` locally. Substitute the actual JAR path for `omicsmatic.jar`. The checks use Python 3.11 or newer, Java 17 or newer, and R 4.6.1. Set `JAVA_HOME` and put Rscript and java on PATH. For original-package verification only, prepare a separate folder with the following trusted files. [compare.py](../../tools/literature/ewas/compare.py) checks the individual SHA-256 values before invoking R.

* From the [source tarball](https://bioconductor.org/packages/3.12/bioc/src/contrib/bacon_1.18.0.tar.gz) (`87f04ebfadb595f03d7692d33ca2a7613912762119f2f60a43bf960334fc6433`), keep the original `bacon/R/BaconClass.R`, `bacon/R/BaconMethods.R` and `bacon/R/bacon.R`. Copy the x64 `bacon.dll` from the [Windows ZIP](https://bioconductor.org/packages/3.12/bioc/bin/windows/contrib/4.0/bacon_1.18.0.zip) (`ca0495d3b6a195ed352aa7f79dac50d928431adf8a7a5c8930f347c4f929b077`) to the folder root. The check loads only these single-vector routines.
* Under `smoke/`, preserve the paths `R/SSc.R`, `R/epismoker.R`, `inst/extdata/Illig_data.tsv`, `data/Illig_data.RData` and `data/dummyBetaData.rda` from the pinned EpiSmokEr revision above.

Run from that separate folder with absolute paths to the scripts and JAR. Each output path must be new. The study download is approximately 426 MB. Allow several GB for extracted tables and checks.

```powershell
$tools = "C:\path\to\OmicsMatic\tools\literature\ewas"
$jar = "C:\path\to\omicsmatic.jar"
python "$tools\compare.py" . $jar controls
if ($LASTEXITCODE -ne 0) { throw "Check the original packages and versions" }
python "$tools\study.py" --out tables
if ($LASTEXITCODE -ne 0) { throw "Check the Zenodo download and member hashes" }
python "$tools\compare_study.py" tables $jar study
if ($LASTEXITCODE -ne 0) { throw "Inspect the per-trait logs and comparison" }
Rscript --vanilla "$tools\study_fits.R" tables original
if ($LASTEXITCODE -ne 0) { throw "Check the bacon runtime and raw columns" }
```

Review `controls/summary.json`, `tables/metadata.json` and `study/summary.json`. Compare each `original/TRAIT.tsv` with `study/TRAIT/fresh/trace.tsv` by iteration, including all nine parameter columns. The R script prints the trait, bias, inflation and strict hit count for comparison with the corresponding `fit.tsv`. Check every mismatch before interpreting new results.
