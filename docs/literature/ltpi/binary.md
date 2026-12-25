# Estimating LTPI scores from binary traits

Use `ltpi binary` to build research phenotypes for a GWAS. P147 used LTPI 1.0 to combine information across related traits. This Java command implements the binary fit and supplies both inputs to the quantitative stage. A score is on a latent scale. It is neither an absolute disease probability nor a clinical classification. [P147 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/#Sec24) · [Authors’ release](https://doi.org/10.5281/zenodo.14531633)

## Run the published example

Use the `example` directory from the authors’ archive. The analysis commands below use Java alone.

```sh
omicsmatic ltpi binary --bin example/binput.txt \
  --prevalence example/prevalence.txt --pi trait_A \
  --gencov example/genetic_covariance_bin.txt --seed 143 --nsample 50000 --out binary
omicsmatic ltpi quantitative --con example/qinput.txt \
  --gencov example/genetic_covariance_con.txt --bout binary/result --out updated
```

**Check the target before fitting.** The first row with a nonmissing prevalence determines the target. Use `--pi` to guard against selecting the wrong trait. Supply a whitespace-separated table with columns `TID` and `prev`. Each retained prevalence must be strictly between zero and one. Use population prevalences appropriate to the study. Enter `NA` to omit a trait.

* Supply a tab-delimited `--bin` table with unique, single-token `IID` values and named trait columns. Use 1 for cases, 0 for controls and X, NA or an empty cell for missing status. A missing target still permits estimation. Missing traits consume random draws. Even an entirely missing pattern has Monte Carlo variation.
* Supply square, tab-delimited `--gencov` and optional `--envcov` matrices with column headers and no row labels. Rows must follow the order of their own columns. Each matrix and the phenotype table are independently matched to prevalence order. Other traits are ignored. Without `--envcov`, the diagonal is one minus the genetic diagonal and all other environmental entries are zero. [Preparing inputs from LDSC](covariance.md)
* Record the dataset, prevalence order, covariance matrices, seed and draw count. A single legacy NumPy-compatible MT19937 stream processes observed configurations in sorted order. Changing the set of observed configurations can change later scores even with the same seed. Output rows follow the original sample order.

## Read the results

The `result.config_summary` table contains one row per observed pattern (`CONF`), the estimated genetic liability (`EG`) and the release's spread statistic (`G_SE`). The compressed `result.ltpi_scores.gz` has `IID`, `LTPI` and `CONF`. Use the common prefix `result` with `--bout`. With `--rint`, LTPI uses average ranks over individuals, so duplicates affect the ranks. The configuration table retains raw scores as `EG_obs` and places transformed scores in `EG`. The sample table adds raw `EG`. The quantitative stage consumes the transformed configuration mean if rank normalization was requested.

**Interpret G_SE by branch.** It does not measure Monte Carlo error. For one trait the release draws a million genetic and then a million environmental normal variates per observed pattern, regardless of `--nsample`. It computes the mean and population standard deviation of retained genetic draws. With multiple traits, each of two GHK simulations uses `--nsample` draws per pattern. For a pattern, the first simulation truncates latent normals sequentially using the Cholesky factor of the total covariance. Each weight is the product of conditional interval probabilities. Genetic liability uses the Cholesky factor of the genetic covariance applied to the same latent draws. The second pass subtracts the first pass's weighted total-liability mean from the bounds. Its weighted root mean square of the target genetic draws gives `G_SE`. [Original implementation](https://github.com/cuelee/LTPI/blob/e12c6ffd3fd447c34643485395babdc0db564619/framework/ghk_algorithm.py)

## Warnings and recovery

**SKIP3** means a file was unavailable. Restore the path named in `WARNINGS.md` and retry with a new output directory. **FAIL2** means invalid input or an unresolved numerical calculation. No score pair is published in either case. Check the target, unique IDs, matrix order, scales and conditioning. Extreme truncation bounds or zero total weight stop the calculation. For rare traits, inspect variation across seeds and sample sizes before using the results.

The native covariance reader tolerates tiny roundoff asymmetry and follows the release's replacement of negative eigenvalues with 10⁻⁹. Review any correction before interpreting the output. A repeated eigenvalue within a correlated block can yield a different reconstruction in the original general eigensolver. Java uses an orthogonal basis. For upstream joint trait selection, requested shrinkage, or automatic covariance retries use [the original adapter](ORIGINAL.md) and check its documented limitations. The native command leaves a failed factorization or simulation visible. It never silently changes to an independent environmental model to retry it.

## Verify against LTPI 1.0

The [verification driver](../../../tools/literature/ltpi_binary/verify.py) checks the SHA-256 of the archive and runs the unmodified scripts with an explicitly seeded Python process. Use a trusted local copy of Zenodo record 14531633. With Python 3.12 the tested versions were NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3, scikit-learn 1.7.2, Numba 0.63.1 and llvmlite 0.46.0. With pandas 3.0.1, the original quantitative routine attempted to write a read-only array. Use the tested pandas version for this comparison.

```sh
python tools/literature/ltpi_binary/verify.py --archive LTPI-main.zip \
  --jar omicsmatic.jar --work new-verification-directory
```

For each package the verifier compared 124 numeric fields across 29 configuration rows, 31 individual binary rows and eight downstream updates. The largest absolute difference from the archived release was 1.09e-14. It also checked sample IDs, pattern order, missing-input skips and target mismatch failures. All input data were synthetic or from the archived example. These checks do not reproduce the UK Biobank analysis. [Results and input versions](BINARY-RESULTS.json)
