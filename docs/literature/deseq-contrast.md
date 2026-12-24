# Compare groups with a DESeq2 numeric Wald contrast

Use `deseq2-tools fit --contrast weights.tsv` when the effect you want is a linear combination of unshrunken log2 coefficients. The Java model accounts for shared uncertainty. Subtracting coefficients and treating their standard errors as independent can give a different P value.

**Check direction before testing.** For C relative to B, a positive effect means higher expression in C. Check the design coding, especially for interactions. Supply the complete feature family for the contrast. The command runs one contrast per output directory and adjusts across features within that run. It does not correct across separate contrasts.

## Compare two groups that share a reference

Suppose the full design has columns `sample`, `Intercept`, `B`, `C` and `batch`, with group A as the reference. Include one row per sample in count-column order. Use this UTF-8, tab-separated `weights.tsv` to estimate C minus B at a common batch value.

```tsv
coefficient	weight
Intercept	0
B	-1
C	1
batch	0
```

List every numeric design column once in its original order, including the zeros. Use finite weights with at least one nonzero entry. A weighted average with 0.5 for each of B and C compares the average **on the log2 scale** to A. The command preserves the supplied scale. Doubling all weights also doubles the standard error and changes the interpretation of a fixed threshold.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar deseq2-tools fit --counts counts.tsv --design design.tsv --size-factors size-factors.tsv --dispersions dispersions.tsv --contrast weights.tsv --out C-vs-B --no-config --no-log
```

The `pair` control under [Verification](#verification) supplies these files with the weights named `contrast.tsv`. Use `--alternative greater --lfc-threshold 1` to test whether C exceeds B by more than one log2 unit. Review the [Wald alternatives](deseq2-wald.md), [count formats, normalization and dispersion choices](deseq2-fit.md). Use `--coefficient` for a single named coefficient or an LRT. A numeric contrast and a named coefficient cannot be requested together. Formula and factor-level specifications, prior fitting, shrinkage and list contrasts remain in the [R workflow](../../examples/deseq2-inference/README.md).

## Read results and resolve warnings

- Check `contrast.tsv` and the input hash in `manifest.yaml`. Inspect `results.tsv` and `audit.tsv` before using `selected.tsv`. Review Cook’s exclusions and independent filtering separately.
- **Inspect any IDs in `contrast-zeros.tsv`.** For mixed-sign weights, DESeq2 sums the design columns having nonzero weights for each sample. A nonzero sum includes the sample. Signed design values can cancel. If a nonempty row has no counts in the included samples, the effect becomes zero and retains its calculated SE. In the zero-threshold examples, P is 1 for a two-sided test and 0.5 for a lower-tail test. A globally empty row instead has missing test results.
- **SKIP3** means a required file or runtime is unavailable. Restore the named file or supply `--rscript PATH` with DESeq2 1.52.0 in `R_LIBS` for dispersion estimation or optimizer retries. If installation is prohibited, skip the analysis. The Java run needs no R installation when supplied dispersions suffice and no retry is required.
- **FAIL2** indicates an invalid request or a failed calculation. Inspect `WARNINGS.md`, correct the design, weights or input family and retry in a fresh directory. Do not drop failed rows to force a result.

## Calculation

The effect is the dot product of the weight vector and the fitted log2 coefficients. The Java implementation reconstructs the fitted means with the supplied normalization and the same `--minmu` floor at both fitting and contrast stages. For working weights W, design X and contrast c, it solves (XᵀWX + λI)v = c by triangular solves using the augmented QR factor, where λ = 10⁻⁶ / ln²(2). The log2 SE is the Euclidean norm of √W Xv divided by ln(2). This includes the off-diagonal covariance. See [DESeq2 1.52.0](https://bioconductor.org/packages/3.23/bioc/html/DESeq2.html), `getContrast` and `contrastAllZeroNumeric` in R/results.R and `fitBeta` in src/DESeq2.cpp.

## Verification

In the catalog, [P098](https://doi.org/10.1038/s41588-026-02745-1) used DESeq2 1.40.2 for pairwise testing and also performed shrinkage. The following benchmark checks the unshrunken numeric calculation in 1.52.0 on independent data. It does not reproduce P098.

1. Obtain the three public GSE50760 files into `inputs` with their original filenames. Download the [NCBI integer counts](https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE50760&format=file&file=GSE50760_raw_counts_GRCh38.p13_NCBI.tsv.gz), [family SOFT record](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50760/soft/GSE50760_family.soft.gz), and [series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50760/matrix/GSE50760_series_matrix.txt.gz). The [preparation script](../../tools/literature/idep244_human/gse50760_prepare.py) verifies their hashes and matches metadata from both GEO records. Use Python with assertions enabled. Only `counts.csv` and `samples.tsv` are needed from the prepared directory. Ignore the additional iDEP request files.
2. Use Java 21, Python 3.11 or later and R with DESeq2 1.52.0. Start from the repository root with new output directories.

```sh
python -B tools/literature/idep244_human/gse50760_prepare.py inputs prepared
Rscript --vanilla tools/literature/deseq2_fit/contrast.R controls prepared
python -B tools/literature/deseq2_fit/contrast.py --java java --jar build/cli/omicsmatic-0.4.1.jar --controls controls --out checked
```

The [recorded checks](deseq-contrast/RESULTS.json) compare all 16,313 rows across 12 contrasts. Eleven synthetic cases exercise interactions, signed columns, fractional weights, direction, thresholds, exclusion, gene-specific normalization and filtering. Each numeric value must be within 10⁻⁸ × max(1, |reference|). Missingness, row order, zeroed IDs and selected IDs must agree.

For the [GSE50760 example](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50760), we chose a separate screen of at least one count per million in each of 54 samples. Among 39,376 genes, 12,353 passed. The 20-column design adjusts for 18 patients and compares metastasis to primary tissue with normal tissue as the reference. R switched from a parametric to a local dispersion trend. Both Java packages used the size factors and dispersions exported by R. Both selected the same 1,048 IDs as R at BH-adjusted P below 0.05. The comparison checks calculation agreement under these inputs. Biological interpretation requires a separate study analysis.
