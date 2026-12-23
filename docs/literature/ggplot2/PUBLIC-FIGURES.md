# Public human genetics figures

## Splicing QTLs across 19 blood cell types

[Native stacked bars and total points](BARS.md) now cover both P073 sources. The historical comparisons below retain their original versions and scope.

P073 Figure 3a overlays sGene counts on stacked proportions of genes with one, two, three, four or at least five independent sQTLs. The authors’ script groups by cell type and gene, caps the category at five, and draws a count layer using `position="fill"`. The point height is the sGene count divided by 1.10 times the largest cell-type total. The script lists 15,106 internal records after annotation merging. The Figure 3a source workbook contains 11,577 association rows, including comma-separated gene labels. [Study](https://doi.org/10.1038/s41588-024-02019-8) · [Authors’ code](https://github.com/boxiangliulab/AIDA_phase1_sQTL/blob/81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure3/Figure3A.R)

**Specify which counts you used.** Splitting the workbook’s gene labels yields 13,961 assignments and 11,480 distinct cell-type/gene pairs. Supplementary Table 4 sums to 10,717. The published points sum to 12,154. Every cell-type total differs across the three constructions. Of 95 cell-type/category counts, 50 workbook values agree with the figure. The authors’ exact intermediate annotation table remains unavailable. [Per-cell comparison](P073-PLOTTED-COUNTS.tsv)

We calibrated 19 red point centers against six printed ticks in the vector PDF and measured 88 positive bars. Seven empty categories complete the 19-by-5 grid. Each cell type’s rounded bar counts sum to its rounded point total. The greatest distance from an integer was 0.0533 gene for a point and 0.0406 gene for a bar. One replay checks the published geometry using these measured counts. A second applies the documented counting procedure to the public workbook. The underlying gene identities for figure-derived counts remain unknown. [Vector measurements](PUBLIC-FIGURE-READBACK.json) · [Data comparison](PUBLIC-FIGURE-COMPARISON.json)

## Rare CNVs and loss-of-function intolerance

P114 Extended Data Figure 7 compares gnomAD v2 pLI between schizophrenia risk genes and other tested genes. We joined all 3,413 published gene/CNV-type tests to the 155 significant gene/type rows in Supplementary Table 15 and gnomAD v2.1.1 gene-level pLI using Ensembl gene IDs. The release represents 2,857 distinct gene IDs. A finite pLI was available for 3,242 rows. The four upper quartiles calculated separately by CNV type agree with the published raster within 0.630 pixel on its 771-pixel pLI scale. [Study](https://doi.org/10.1038/s41588-026-02732-6) · [Association results](https://doi.org/10.5281/zenodo.19057959) · [Hinges and outliers](P114-PLOTTED-HINGES.tsv)

| CNV | Finite nonrisk / risk | Printed P | Pooled two-sided t-test | Welch t-test | Two-sided rank-sum |
|---|---:|---:|---:|---:|---:|
| Deletion | 1,348 / 97 | 0.0025 | 0.00115 | 0.00892 | 0.00250 |
| Duplication | 1,746 / 51 | 0.000011 | 0.0158 | 0.0340 | 0.0000111 |

**Report the comparison population and the statistical test.** The caption gives 3,311 and 3,360 nonrisk counts, equivalent to all tested rows minus the 102 deletion or 53 duplication risk rows. Within the respective CNV types there are 1,404 and 1,854 nonrisk rows before excluding missing pLI values. The upper quartiles support the type-specific groups. Both printed P-values agree at displayed precision with the rank-sum test, with or without continuity correction. The caption specifies a two-sided Student’s t-test. The released script named `efig7.r` draws a burden forest plot. The original pLI testing command remains unknown. [Both comparison populations and tests](P114-TEST-COMPARISON.tsv) · [Authors’ figure script](https://github.com/yu-1011/EAS_SCZ_rCNV_analysis/blob/96e6006a220d631c99a3877a78c9b7b21021d5ae/plot/extended_figure/efig7.r)

## Packaged validation

The native and original commands completed twelve runs across ggplot2 3.4.2 and 4.0.3. For each version we compared 5,289 numerical fields with a direct R reference. The largest absolute difference was 4.17 × 10⁻¹⁶. Both engines recovered all four CNV boxes and the same 636 outliers in order. Both emitted warnings for the 171 unavailable constraint values. The original multi-layer command also matched 88 positive bars from the printed splicing figure and 87 from the workbook, with 19 overlay points for each. [3.4.2 package checks](PUBLIC-FIGURES-PACKAGED-342.json) · [4.0.3 package checks](PUBLIC-FIGURES-PACKAGED-403.json)

The final package also reproduced the point and fill colors for all 107 plotted bars and points from the printed data and all 106 from the workbook-derived data. The six right-axis ticks from 0 to 1,500 matched on both releases. The count-axis multiplier was 1,653.3 for the printed data and 1,563.1 for the released workbook construction. The numerical layer and outlier comparisons passed again on the same final JAR. [Final 3.4.2 checks](PUBLIC-FIGURES-FINAL-342.json) · [Final 4.0.3 checks](PUBLIC-FIGURES-FINAL-403.json)

## Replay

Use Python 3.11 or later with PyMuPDF and Pillow, and R with readxl, jsonlite and ggplot2. The PDF measurements used PyMuPDF 2.2 and Pillow 13.0.0. The original layer reference used R 4.6.2, readxl 1.4.5 and ggplot2 4.0.3. Set `TOOLS` to the absolute path of the project's `tools/literature/ggplot2` directory, and supply the packaged JAR, Rscript and private ggplot2 library paths. Run in a new working directory. The source program checks the original bytes against SHA-256 before analysis. [Reference archive and restore instructions](PUBLIC-FIGURE-REFERENCES.json)

```sh
python3 "$TOOLS/public_figure_sources.py" inputs
python3 "$TOOLS/public_figure_readback.py" inputs figure-marks
Rscript --vanilla "$TOOLS/public_figure_reference.R" inputs figure-marks reference
python3 "$TOOLS/public_figure_verify.py" "$JAR" reference "$RSCRIPT" "$GG_LIBRARY" packaged 4.0.3
```
