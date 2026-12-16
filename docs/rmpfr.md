# Recovering extremely small P values with Rmpfr

A printed zero contains too little information to reconstruct a probability. Start with the statistic that produced it. The [R040 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/) reports using Rmpfr 0.9-4 with up to 10,000 bits to recover small interaction probabilities before Cauchy combination. The study describes that procedure without giving its exact recovery calls. This command runs the original R package using explicit test assumptions.

## Run

Use an R installation with the [archived Rmpfr 0.9-4 source](https://cran.r-project.org/src/contrib/Archive/Rmpfr/Rmpfr_0.9-4.tar.gz), R package `gmp`, and system GMP and MPFR libraries. Compiling the source also needs a compiler plus development headers for R, GMP and MPFR. Use a private library when a different version is already installed. In an environment where installation is permitted, the following commands install only the R packages. Ensure the system dependencies are available first.

```sh
mkdir -p "$HOME/R/rmpfr-0.9-4"
export R_LIBS="$HOME/R/rmpfr-0.9-4"
Rscript --vanilla -e 'install.packages("gmp", lib=Sys.getenv("R_LIBS"), repos="https://cloud.r-project.org")'
Rscript --vanilla -e 'install.packages("https://cran.r-project.org/src/contrib/Archive/Rmpfr/Rmpfr_0.9-4.tar.gz", lib=Sys.getenv("R_LIBS"), repos=NULL, type="source")'
Rscript --vanilla -e 'library(Rmpfr); stopifnot(packageDescription("Rmpfr")$Version == "0.9-4")'
```

Save this example as a tab-separated `terms.tsv`. Each group represents one analysis unit. Each test must occur once per group. A dot denotes the unused auxiliary field. Enter decimal strings, including scientific notation. Keep the sign of a Z statistic or beta.

```tsv
group	test	kind	value	aux
A	age	z	-60	.
A	sex	wald	0.610	0.0157
A	joint	chisq	1700	7
A	existing	p	1.23e-520	.
```

```sh
java -jar omicsmatic.jar rmpfr recover --input terms.tsv --rscript "$(command -v Rscript)" --out tails --bits 10000 --digits 60 --combine cauchy
```

| kind | value | aux | Computation |
| --- | --- | --- | --- |
| `z` | Z statistic | `.` | Two-sided normal tail |
| `wald` | Effect estimate | Positive standard error | Two-sided normal tail at beta divided by SE |
| `chisq` | Nonnegative statistic | Integer degrees of freedom from 1 through 1000 | Upper chi-square tail |
| `p` | Existing probability strictly between zero and one | `.` | Preserve decimal input at the requested precision |

For Z and Wald tests the R code calls MPFR's complementary error function at the absolute Z score divided by the square root of two. For chi-square statistics it uses the regularized upper incomplete gamma recurrence, accumulating positive terms from the half-integer or integer base case. The optional equal-weight Cauchy method averages cotangents of π times P, then evaluates the Cauchy survival probability via reciprocal arctangents. This avoids subtracting a tiny P from 0.5. Use `acat-tools` separately to study ACAT 0.91 source behavior. Check sensitivity to working precision when extreme terms have opposite signs.

Default `--combine none` returns only component probabilities. The working precision is 128 through 10,000 bits, default 10,000. Display precision is 16 through floor(0.301 × bits) − 10 significant digits, default 60 or the permitted maximum if lower. The default timeout is 3,600 seconds. Increase `--timeout-seconds` for large batches. For screening, recover the small subset of extreme tests, then combine them with the remaining nonzero component P values.

## Results and warnings

`results.tsv` contains the supplied fields, `p` and `neg_log10_p`. With `--combine cauchy`, `combined.tsv` also reports each group, its number of tests, P and −log10(P). Read the numeric output as text or high-precision decimals. Ordinary floating-point software may convert small values back to zero. Check `analysis-status.json`, `WARNINGS.md` and `manifest.yaml` for the result status, actual versions and file digests.

- **SKIP3** means the input, Rscript, Rmpfr 0.9-4 or a dependency is missing. Restore it or install it where permitted. If installation is prohibited, skip the dependent analysis.
- **FAIL2** means no complete result was admitted. Check the reported row, identifiers, precision, timeout and endpoint values. Supply the underlying statistic for a reported zero. Cauchy combination requires strictly interior probabilities. Correct the cause and retry in a new directory.
- **Rounded inputs give approximations.** Precision cannot recover coefficients lost to rounding, reconstruct a joint test from one coefficient or supply a missing model. Do not substitute a Wald statistic for a likelihood-ratio test.

## Public study check

The [public supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx) provides rounded numbers. Table S33 has two single-environment interaction probabilities printed as zero in column X with accompanying effect and SE in columns Y and Z. The two-sided Wald approximations from those displayed values were 3.2203 × 10⁻³³⁰ at row 6 and 4.7993 × 10⁻¹¹³⁹ at row 274. Even half a unit in the last displayed input digit can shift the answers by orders of magnitude. The [numeric record](literature/rmpfr/comparison.json) reports this sensitivity. Joint tests without sufficient statistics remain unresolved.

For all 42 rows of Table S14, we combined the ten reported probabilities in columns D through M with equal weights. In 28 rows the result rounded to the number printed in column C. Allowing half a unit in each input and output's last displayed digit produced overlapping ranges for 41 rows. **Row 6 remains discrepant** at 3.95104 × 10⁻¹⁴ versus the reported 3.97 × 10⁻¹⁴. The source of that discrepancy is unresolved.

To repeat the comparison, use Python with `mpmath`, Rscript with the pinned R package, and a fresh output directory. The [script](literature/rmpfr/compare.py) checks the workbook digest, runs the CLI, compares 10 tails at 10,000 bits and 46 groups at 256 bits with independent 100-decimal calculations, and runs [direct Rmpfr checks](literature/rmpfr/direct.R) at 512 bits. The script deliberately exercises two failures and a missing-runtime skip. A successful check writes `comparison.json`.

```sh
python3 docs/literature/rmpfr/compare.py omicsmatic.jar "$(command -v Rscript)" 41586_2025_10054_MOESM3_ESM.xlsx fresh-comparison
```
