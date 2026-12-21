# MTAG maximum false discovery rate and equivalent sample size

Use `mtag-tools maxfdr` after you have aligned the common variants and obtained the genetic (Omega) and residual (Sigma) covariance matrices. This native Java calculation uses the [MTAG 1.0.8 equations](https://github.com/JonJala/mtag/blob/9e17f3cf1fbcf57b6bc466daefdc51fd0de3c5dc/mtag.py#L888-L1072) and [simplex search](https://github.com/JonJala/mtag/blob/9e17f3cf1fbcf57b6bc466daefdc51fd0de3c5dc/mtag.py#L1181-L1287). It runs offline on Java 17 or later. For upstream parsing, harmonization, LD score regression, covariance estimation, constrained models or spike-and-slab fitting see the [original MTAG adapter](MTAG_INTEGRATION.md).

**Check allele orientation and trait order before running.** All files must describe the same analysis. A swapped sign or transposed trait order may still give numeric answers. Verify the sample definitions and input QC separately.

## Inputs

- Supply one tab-separated file with literal header `variant`, `Z1`, `N1`, `Z2`, `N2` and further alternating Z/N pairs up to eight traits. Each distinct variant appears once. Include the complete aligned set used for estimation. Use finite signed Z statistics and per-variant effective sample sizes that are positive after rounding and at most 10⁹. No imputation or allele flipping occurs.
- Supply each covariance as a whitespace-separated matrix of numbers without row or column names, using the same trait order. Use finite, explicitly symmetric, positive-definite matrices from the unconstrained fit. Preserve the original precision. The program rejects invalid matrices without repairs.
- Use a fresh output directory. For large studies allow memory for the distinct IDs, and disk space for the full grid and any requested effect table. Keep unpublished data private.

## Reproduce three controls

From the repository root, replace `omicsmatic.jar` with a JAR built from this revision. The first line needs Python 3.11+ with the standard library and the [original controls archive](mtag-workflow-development/controls.zip). It checks the paper records online. Add `--offline` to skip only the paper check. The subsequent commands run in Java alone.

```sh
python -B tools/literature/mtag-fdr/verify.py --jar omicsmatic.jar --out comparison.json --examples data
java -jar omicsmatic.jar mtag-tools maxfdr --omega data/default/omega.txt --sigma data/default/sigma.txt --input data/default/input.tsv --effects true --out default
java -jar omicsmatic.jar mtag-tools maxfdr --omega data/parallel/omega.txt --sigma data/parallel/sigma.txt --input data/parallel/input.tsv --intervals 2 --p-sig 5e-8 --n-mode mean --effects true --out parallel
java -jar omicsmatic.jar mtag-tools maxfdr --omega data/ldsc/omega.txt --sigma data/ldsc/sigma.txt --input data/ldsc/input.tsv --intervals 2 --effects true --out ldsc
```

The folder names refer to the source runs. The Java examples consume the saved covariances from those runs. The two-interval examples deliberately reproduce coarse controls. Reducing the interval count changes the statistical search.

## Interpret results

**Review WARNINGS.md and analysis-status.json first.** On exit 3 (SKIP3), restore missing files or leave the analysis skipped. On exit 2 (FAIL2), correct the named input, covariance, option or numerical problem. Retry in a new directory. A mean adjusted GWAS chi-square of exactly one leaves equivalent N undefined and fails the analysis. Treat low chi-square results and nonpositive equivalent N as warnings.

- **summary.tsv** gives one row per trait in input order, numbered from one. GWAS mean chi-square is mean(Z²) divided by the corresponding Sigma diagonal. MTAG mean chi-square is mean((beta/SE)²). Equivalent maximum N is the original maximum N times (MTAG mean chi-square − 1) divided by (GWAS mean chi-square − 1). The maximum is used at full precision before truncating each displayed N toward zero. Never replace a variant's own N with this trait summary.
- **prob_grid.txt** lists accepted probability vectors without headers. For two traits the state order is 00, 01, 10, 11, with trait one on the left. The default ten intervals allow multiples of 0.1. Each pair must have positive joint causal mass even when the observed covariance is zero. The search excludes non-positive-semidefinite conditional covariances. A near-zero pivot in three or more dimensions triggers exact rational assessment of the binary64 matrix. Floating-point eigensolvers can disagree at the boundary.
- **fdr_mat.txt** gives a false discovery rate for each accepted row and trait. The two-sided threshold defaults to 5 × 10⁻⁸. The summary reports the largest rate on this finite grid and the first maximizing zero-based row index. See manifest.yaml for input hashes and counts of accepted and rejected candidates. The four-million candidate limit is checked before filtering. No automatic grid reduction occurs.
- **effects.tsv** appears with `--effects true`. It gives each variant's original N, standardized beta and SE, Z and two-sided P. The published control files use an allele scale. Multiply their beta and SE by √(2f(1−f)) using their reported allele frequency f to compare with these standardized results.

For the grid, `--n-mode mean` rounds each variant N to nearest with ties to even and then averages within trait as in the original default. The optional `--n-mode exact` weights the conditional tail probabilities across distinct rounded N profiles by variant count before forming the FDR ratio. This extension can take much longer. Neither option rounds N for calculating variant effects.

## What was verified

The [comparator](../../tools/literature/mtag-fdr/controls.py) checks the archived source and object digests, all 4,109 accepted probability rows, 12,327 FDR values, nine summaries and 66,000 variant-by-trait results from three unchanged MTAG runs. It excludes the separately fitted spike-and-slab control. To exercise the four-trait default size independently, run the following calculation with scratch space for two large text matrices.

```sh
python -B tools/literature/mtag-fdr/four_traits.py --jar omicsmatic.jar --out four.json
```

This synthetic check uses four independent traits, counts accepted points by inclusion-exclusion and compares every FDR with a two-component normal mixture. The [paper audit](../../tools/literature/mtag-fdr/studies.py) verifies reported values and definitions against versioned article text. Original study-level fits were not reproduced.

| Study | Interpretation |
| --- | --- |
| [P077](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807864/) | Four traits. Reported maximum FDRs for peak velocity, mean gradient, valve area and stenosis are 0.015, 0.014, 0.012 and 0.003. The authors' effective sample sizes alone cannot recover the input matrices. |
| [P088](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/) | The authors report a roughly 73% effective sample size increase and maximum FDR of 0.03. Their SNP-specific size is derived separately from frequency and SE. |
| [P090](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631752/) | The reported maximum FDR is 0.027. Imaging counts differ between Results (36,203) and Methods (36,083). Preserve both and confirm the analysis population before reuse. |
| [R048](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) | MTAG is a comparator. The paper's local FDR concerns shaPRS heterogeneity. No explicit MTAG maximum FDR was found in the article body. |
