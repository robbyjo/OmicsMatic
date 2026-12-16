# MAPIT marginal epistasis scans

[Fu et al., Nature Genetics, R013](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695669/) benchmarked MAPIT runtime on UK Biobank array data and used FAME for their main association analysis. R013 describes a three-day budget on an AMD EPYC 7501 machine and reports that 20,000 individuals and 10,000 variants exceeded that budget. [Supplementary Figure 8, PDF page 24](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695669.1/41588_2025_2411_MOESM1_ESM.pdf#page=24) describes two comparisons. For the first, keep 10,000 individuals fixed and vary the included markers. For the second, keep 10,000 markers fixed and vary the individuals. To run a comparable series, prepare one authorized dosage table for each input size and run the same benchmark mode in a new directory for each. Preserve the row and column sets. The paper does not identify every input subset or test option. The original cohort requires controlled access. Only the software comparison below uses simulated data.

The [cited repository](https://github.com/lorinanthony/MAPIT/tree/5d28d1cc68fed962ce13f26a28e324666b8de199/Standard%20Version) is the original univariate software. The tested revision and Standard Version are explicit implementation choices. The [method](https://doi.org/10.1371/journal.pgen.1006869) estimates a variant's total pairwise interaction component with all other included variants. It cannot identify a specific interaction partner. This implementation supports the standard quantitative model with an intercept and the focal marker. Binary traits, extra covariates, common-environment matrices and the separate OpenMP Version are outside this comparison.

## Required actions and warnings

* **SKIP3.** Restore missing inputs or supply the matching source, R executable, packages and compiler. Increase Java heap size if the native scan reports insufficient workspace. If installation is prohibited, keep the analysis skipped.
* **FAIL2.** Correct malformed data, singular systems, command settings or execution errors. If the time budget expired, reduce the benchmark dimensions or adjust the budget. Retry in a new output directory.
* Check `analysis-status.json`, `WARNINGS.md`, `manifest.yaml` and, for R runs, `provider.log` and `versions.txt`. Signed estimates and PVE can be negative or outside [0,1]. Do not treat them as calibrated probabilities. Exclude rows with invalid standard errors, nonfinite statistics or out-of-range p-values. Investigate zero p-values. The original Davies wrapper does not report numerical fault codes.
* Both scans use dense sample matrices. Doubling the sample count roughly quadruples matrix memory. The Java test uses three dense double matrices plus dosages and working vectors. Allow additional memory for R. Use small synthetic runs first.

## Input and commands

Use one tab-separated table with unique headers. Put `sample` first and `trait` second, followed by at least two marker columns. Supply at least five unique samples with a varying quantitative trait, complete finite dosages in [0,2] and no constant markers. Both modes center each marker and divide by its sample standard deviation as in the original simulation tutorial. Set thread limits explicitly for comparable runs.

```sh
java -jar omicsmatic.jar mapit normal --input simulation.tsv --out native-run
```

`normal` computes every marker's moment estimates and two-sided Z-test in Java. For each marker, the command omits it from the additive kernel, multiplies that kernel on both sides by its diagonal dosage matrix, then projects both kernels and the trait off the intercept and focal dosage. It solves the three-component trace equations and computes the source plug-in standard error. `results.tsv` includes marker, test, estimate, SE, p and PVE. The Java elapsed time includes standardization and fitting.

For the original timed runs, download [MAPIT.R](https://raw.githubusercontent.com/lorinanthony/MAPIT/5d28d1cc68fed962ce13f26a28e324666b8de199/Standard%20Version/MAPIT.R) and [MAPIT.cpp](https://raw.githubusercontent.com/lorinanthony/MAPIT/5d28d1cc68fed962ce13f26a28e324666b8de199/Standard%20Version/MAPIT.cpp) into the same directory, preserving original line endings. The command checks both SHA-256 hashes before execution. Install R with development headers, a C++ compiler with OpenMP, make and the required packages in your environment. The Linux comparison used R 4.6.2, doParallel 1.0.17, Rcpp 1.1.1.1.1, RcppArmadillo 15.2.6.1, CompQuadForm 1.4.4 and truncnorm 1.0.9.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
java -jar omicsmatic.jar mapit benchmark --input simulation.tsv --source /path/to/mapit --rscript /path/to/Rscript --test all --out upstream-run
```

* Choose `--test normal`, `--test davies`, `--test hybrid` (the upstream default) or `--test all` for sequential normal, hybrid and Davies scans. Hybrid uses Davies for normal-test p-values at or below `--threshold` (default 0.05). The original R function returns p-values and PVE, which appear in marker order in `results.tsv`.
* `runtime.tsv` includes method, sample count, marker count and elapsed seconds. The provider times each original MAPIT call, excluding source compilation, TSV parsing and standardization. The first method can incur package-loading overhead. Use separate invocations for cold-start comparisons. The default `--timeout 259200` applies to the entire R process, including compilation and all requested methods.
* Use these timings only for the supplied input, environment and version. Java and R have different timing boundaries. A small successful run cannot establish performance on the original grid.

## Independent verification

Run from the directory containing this guide with Python 3.11 or newer, assertions enabled and the same source files and R packages. Use new paths for the work directory and receipt.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -B mapit/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --source /path/to/mapit --work mapit-check --receipt mapit.json
```

The verifier creates a deterministic synthetic table with 96 individuals and 48 markers. [The direct comparison](mapit/reference.R) calls the original Rcpp normal routine and all three R test modes. The [verifier](mapit/verify.py) checks marker order, 192 native fields, 288 wrapped fields, both hybrid paths, four runtime rows and exits 0, 2 and 3. It records source hashes and numerical differences. Elapsed times may vary.
