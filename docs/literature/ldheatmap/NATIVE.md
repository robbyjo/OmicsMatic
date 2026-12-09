# Native linkage-disequilibrium heatmaps

The Java commands draw a regional LD triangle from a supplied matrix or estimate LD from unphased diploid genotypes. The Taiwan Biobank study's eight labeled square CSV matrices can be supplied directly. [Study release](https://github.com/jlian121/ongoing-selection/tree/84153d705393aae3dab1ac2c62fe8265717fea89/summary_stats/LD_iSAFE)

```shell
omicsmatic ldheatmap plot --matrix region.csv --measure r2 --positions positions.tsv --out region-plot
omicsmatic ldheatmap genotypes --genotypes calls.tsv --measure dprime --positions positions.tsv --out region-fit
```

## Input

Use CSV or tab-separated text. A `.csv` or `.csv.gz` suffix selects comma separation. A `.gz` suffix selects gzip decompression. Marker and sample IDs must be unique within their respective axes.

For `plot`, supply a square numeric matrix. The header contains an identifier field, which may be blank, followed by marker names. The first column contains the same names in the same order. The command takes values directly from above the diagonal. Use `--measure r2` for supplied r² or `--measure dprime` for supplied |D′|. The option labels the values. Convert signed correlations to the intended measure before using this operation.

For `genotypes`, the first header field is `sample`. Subsequent columns contain marker hard calls of 0, 1 or 2 copies of the alternate allele. Use `NA`, `NaN`, `.` or an empty field for missing data. Probability dosages and haploid genotypes require independent processing. Loci with fewer than two observed alleles are omitted with a warning.

An optional `--positions` file has columns `marker` and `position` with one row per input marker in the same order. Supply base-pair coordinates from a single region and assembly. The matrix command preserves the supplied matrix order. The genotype command sorts the surviving markers by position, preserving input order for ties. Without positions the source convention places markers 1 kb apart. The figure identifies this as assumed spacing.

Use `--flip true` to draw diamond-shaped cells beneath a horizontal coordinate map. To set a study-specific palette, pass `--colors palette.txt` with one hexadecimal `#RRGGBB` value per line. List the high-LD color first and low-LD color last. The legend uses the same bins and colors as the plotted cells.

The native port follows the authors’ LDheatmap 1.0-5 source. The 1.0-6 CRAN source used for original execution contains identical active statements in its LDheatmap and map-helper routines. [Upstream 1.0-6 source](https://github.com/cran/LDheatmap/tree/d65416cb9839252cd8bdcc72e47d465d7736e755)

## Computation and output

The genotype command follows the R package's `genetics::LD` data-frame path. It estimates each locus's major-allele frequency from all its observed calls. It constructs the two-locus genotype table from jointly called samples. The reference allele is first in an exact frequency tie. A bounded optimizer fits the major–major haplotype frequency with the R routine's start and stopping tolerance. The fitted haplotype disequilibrium yields r² or |D′|. For low-frequency alleles, an optimum near the boundary can give appreciably different |D′| at tighter tolerances. [Independent likelihood evaluation](LIKELIHOOD.md) · [LDheatmap source](https://github.com/sfustatgen/LDheatmap/blob/510c60056c371127c4a2fc63c0d1b032717bde62/R/LDheatmap.R) · [Original genotype likelihood](https://github.com/cran/genetics/blob/b96215a2ce0d9bac40f63d5747fb5f0efca2ce80/R/LD.R)

| File | Contents |
| --- | --- |
| `ld.tsv` | Numeric marker matrix with the diagonal and lower triangle marked `NA` |
| `pairs.tsv` | Every upper-triangle pair, its LD value, 1-based palette index from dark to light, hexadecimal color and number of jointly called samples when available |
| `markers.tsv` | Plotted markers, base positions and original 1-based marker-column indices |
| `heatmap.svg` | LD triangle with map connectors, marker positions and a 20-step color key in the declared units |

By default, the display uses the original 20 grays. It classifies `1 − LD` with the original right-closed bins. Dark colors show high LD. Missing and out-of-range cells remain transparent. Numerical values outside the display range remain in the table for inspection. [Original rendering conventions](https://sfustatgen.github.io/LDheatmap/reference/LDheatmap.html)

**Warnings and recovery.** Inspect `WARNINGS.md` and `analysis-status.json`. When two loci have no jointly typed individuals, the source objective is flat and its optimizer still returns a number. Exclude those pairs using `n_complete`. For SKIP3, restore the supplied files or select a region with two polymorphic markers. For FAIL2, check the delimiter, labels, row widths, hard-call encoding and coordinates. Use a new output directory on retry.
