# DESeq2 variance stabilization

Pass `vst.tsv` to [sample PCA](deseq2-pca.md) for feature selection, coordinates and an SVG scatter plot.

For regularized log expression, use [native rlog](deseq2-rlog.md) with a per-gene dispersion table or a fresh fit.

**Keep the raw count matrix.** Use the transformed matrix for exploration and visualization. Differential expression tests need the original counts and an appropriate design. A successful calculation does not validate sample identity or study design.

`deseq2-normalize vst` applies a fitted dispersion trend in Java. It accepts raw nonnegative integer counts, supports all three DESeq2 1.52.0 VST trend types and keeps sample and feature order. You can also ask the original DESeq2 package to fit the trend. Java computes size factors, selects any requested subset, applies the transformation to every row and publishes the results. [Study evidence and comparison results](deseq2-vst/RESULTS.json) cover four uses in the current catalog.

## Use a fitted trend without R

Start with a tab-separated UTF-8 file named `counts.tsv`. Give each row and column a unique, nonblank ID. The first column is always named `gene`, including for peak features. The limits are 20 million count entries and 2 million rows.

```tsv
gene	s1	s2
A	0	0
B	1	2
C	4	8
```

For this example, save the following as `trend.tsv`. Replace these illustrative values with a fitted trend for real data.

```tsv
fit	parameter	value
parametric	asymptDisp	0.25
parametric	extraPois	1
```

To preserve the original normalization, supply `factors.tsv` in count-column order. Both the two-column form and the existing normalization export with a third `selected_gene_entries` column are accepted.

```tsv
sample	size_factor
s1	1
s2	2
```

```sh
java -jar omicsmatic.jar deseq2-normalize vst --counts counts.tsv --factors factors.tsv --trend trend.tsv --out frozen --no-log --no-config
```

Both samples have transformed values of 1 for A and 2 for B. With no `--factors`, the default is `--type ratio`. Choose `--type poscounts` explicitly to compute positive-count geometric means and center the sample factors as in `estimateSizeFactors(dds, type="poscounts")`. The standalone matrix helper has different centering behavior. Supplied size factors are used unchanged.

```sh
java -jar omicsmatic.jar deseq2-normalize vst --counts counts.tsv --type ratio --trend trend.tsv --out estimated --no-log --no-config
```

## Estimate a trend in Java

Use `deseq2-normalize vst --counts raw.tsv --engine native --fit parametric --out fitted` to estimate a new dispersion trend without R. The [native fitting guide](deseq2-trend.md) covers mean fits, group designs, fast subsets, per-gene estimates and recovery if a local fit is needed. Keep the original counts for differential testing.

## Estimate a trend with the original package

Use a sufficiently large count table with biological replication. Install the [original DESeq2 runtime](DESEQ2_TOOLS.md) only where permitted. The optional fitting bridge requires R 4.6.1 and DESeq2 1.52.0. Provide the full path to Rscript and, if necessary, a list of existing package directories with the platform's path separator. Keep the input directory private.

```sh
java -jar omicsmatic.jar deseq2-normalize vst --counts raw.tsv --fit parametric --rscript /path/to/Rscript --libraries /path/to/R-library --out fitted --no-log --no-config
```

- The default estimates the dispersion trend with an intercept-only design. Use `--groups groups.tsv` for a single factor. The header is `sample` and `group` separated by a tab. Supply one row per sample in the original order. For a previously fitted design use its actual trend and size factors. The optional bridge performs gene-wise dispersion estimation and trend fitting only. For model fitting, contrasts, rlog or shrinkage use [deseq2-tools](DESEQ2_TOOLS.md).
- Choose `--fit parametric`, `--fit mean` or `--fit local`. A parametric fit may fall back to a local fit upstream. Inspect the recorded actual type. Allow up to 3,600 seconds by default, or set `--timeout` in seconds.
- Omit `--nsub` for a full fit. For the fast `vst` algorithm use `--nsub 1000` or another explicit size. Only genes with normalized mean strictly above 5 are eligible. Java sorts by mean, preserves input order for ties and rounds evenly spaced one-based indices to the nearest even integer on ties. Check the selected IDs in `fit-rows.tsv`. All rows are transformed.
- The command supports sample size factors. Feature-specific offsets and normalization-factor matrices require separate handling. Do not round fractional input, drop zeros, subset the matrix or rename IDs to force a run.

## Interpret the results

Read `WARNINGS.md` and `analysis-status.json` first. `vst.tsv` preserves all rows, including all-zero features. The transformed scale approaches log₂ for large normalized counts. Zero can map to a nonzero value and negative transformed values are valid. `size-factors.tsv` and `trend.tsv` can reproduce the calculation without R. For an upstream fit, the output includes the R session and any logged messages.

The [DESeq2 1.52.0 implementation](../../src/main/resources/org/jlinalg/omics/deseq2-reference/R/vst.R) defines three fitted trends.

| Fit | Parameters and calibration |
| --- | --- |
| parametric | Use `asymptDisp` and `extraPois` from the fitted dispersion function. Java evaluates the algebraically equivalent inverse hyperbolic sine form. |
| mean | Provide a single row with fit `mean`, parameter `mean` and the positive fitted dispersion. |
| local | Provide `max_normalized` and `d1` through `d999` from the local fit. The coordinates are the positive points on the 1,000-point grid uniformly spaced on the inverse hyperbolic sine scale. Java integrates by trapezoids and uses the [FMM cubic spline](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/splinefun.html), calibrated at the 95th and 99.9th percentiles of all gene means. Reuse a sampled grid only for its own matrix. Matching the maximum alone cannot establish that the inputs are the same. |

**SKIP3** means a prerequisite is missing. Restore the file, install the required R packages where permitted or supply a valid fitted trend. **FAIL2** means a calculation failed. Check the sample order, factor values, count units, eligible gene count, design and dispersion estimates. Use a fresh output directory. Neither state admits a partial result table.

## Study roles and verification

| Study | What the evidence supports |
| --- | --- |
| [P086](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807868/) | Separate DESeq2 variance stabilization for each bulk dataset before z scoring and merging. The article does not specify the exact VST function. This corrects the earlier catalog wording. |
| [P092](https://github.com/EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis/blob/ec3570ab3f112b29905a7f744d640f1f3434c173/15caQTL%20part1/7box%20plot/1prepare_mtx.R#L5-L13) | Transform each cell type's peak count matrix with the full function before visualizing selected caQTLs. |
| [P098](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649585/) | Variance-stabilized expression for subgroup comparisons. The reported DESeq2 1.40.2 and 167-sample study analysis remain unverified here. |
| [P137](https://github.com/JacobHouseham/EPICC_transcriptome/blob/ca98c2362073d66297a9d2d552ba8c6b06440fb0/2.gene_expression_normalisation_and_filtering.Rmd#L13-L48) | Compare expression of the same gene across samples. The released script fits a patient design, pools the normal regions into one group and uses the fitted dispersion with blinding disabled. The TPM calculation is separate. |

**The expanded model did not produce a comparison matrix.** Both completed EPICC checks use the patient groups. One estimates the trend without fitting the expanded model. The other calls the full variance stabilization function directly on the grouped dataset. Neither checks outlier replacement or differential expression. The 297 group assignments were checked separately against the authors’ sample naming rules.

The [EPICC reference script](../../tools/literature/deseq2_vst/reference.R) follows the released selection and patient model. The independent comparison checks every input count and transformed value. It uses a fresh DESeq2 1.52.0 fit. The authors' saved model and transformed matrix were unavailable. The original notebook is read as source evidence only.

To reproduce the checks, place the [authors' notebook](https://github.com/JacobHouseham/EPICC_transcriptome/blob/ca98c2362073d66297a9d2d552ba8c6b06440fb0/2.gene_expression_normalisation_and_filtering.Rmd) and four files from [input_files](https://github.com/JacobHouseham/EPICC_transcriptome/tree/ca98c2362073d66297a9d2d552ba8c6b06440fb0/input_files) in `source`. The [checker](../../tools/literature/deseq2_vst/verify.py) lists their names and SHA-256 digests. Use Python 3.11 or later. The commands below use the shorter reference. It fits the dispersion trend to all selected genes with a patient factor and skips the expanded coefficient model and outlier replacement. The reference records `trend-only` and a missing replacement count (`NA`). Remove `--trend-only` to run the full model and the same comparisons in a new directory. The full model can take hours. Only the expanded model can report a number of replacement rows. Use new private output locations and substitute your executable and JAR paths.

```sh
python tools/literature/deseq2_vst/verify.py generate --trend-only --source source --reference original --rscript /path/to/Rscript --libraries /path/to/R-library
python tools/literature/deseq2_vst/verify.py controls --reference original --rscript /path/to/Rscript --libraries /path/to/R-library --jar omicsmatic.jar --out checks
python tools/literature/deseq2_vst/verify.py epicc --source source --reference original --jar omicsmatic.jar --out study-check
```

The [six synthetic controls](../../tools/literature/deseq2_vst/control.R) exercise all trend types, group-aware fitting, the fast subset, positive-count normalization and replay without R. Tolerances are 10⁻⁸ for VST and 10⁻¹² for size factors. No patient-level data are included in the repository.

To check the optional patient-group fit separately, run the following from the repository root after generating the reference. This estimates the dispersion trend without fitting the full expanded model. The last step checks sample and gene order and compares every value with the chosen reference. A different trend, design or input matrix can change the result.

```sh
java -jar omicsmatic.jar deseq2-normalize vst --counts original/epicc/counts.tsv --out patient --fit parametric --groups original/epicc/groups.tsv --rscript /path/to/Rscript --libraries /path/to/R-library --no-log --no-config
```

For another reference, check the direct transformation of a dataset with the group design before fitting an expanded model. Run this R code from a new directory named `original/direct`.

```r
suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(getRversion())=="4.6.1",as.character(packageVersion("DESeq2"))=="1.52.0")
tbl <- read.delim("../epicc/counts.tsv", row.names=1, check.names=FALSE)
design <- read.delim("../epicc/groups.tsv", row.names=1)
stopifnot(identical(rownames(design),colnames(tbl)))
design$group <- factor(design$group)
dds <- DESeqDataSetFromMatrix(as.matrix(tbl),design,design=~group)
dat <- assay(varianceStabilizingTransformation(dds,blind=FALSE))
stopifnot(identical(dimnames(dat),dimnames(tbl)),all(is.finite(dat)))
write.table(data.frame(gene=rownames(dat),dat,check.names=FALSE),"expected.tsv",row.names=FALSE,quote=FALSE,sep="\t")
```

Run the comparisons from the repository root with Python 3.11 or later.

```python
from pathlib import Path
from runpy import run_path

compare = run_path("tools/literature/deseq2_vst/verify.py")["compare"]
print(compare(Path("original/epicc/factors.tsv"), Path("patient/size-factors.tsv"), 1e-12))
print(compare(Path("original/epicc/expected.tsv"), Path("patient/vst.tsv"), 1e-8))
print(compare(Path("original/direct/expected.tsv"), Path("patient/vst.tsv"), 1e-8))
```
