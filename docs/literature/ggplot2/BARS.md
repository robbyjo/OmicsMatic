# Native ggplot2 bars and total counts

Use `ggplot2 render --geom bar` to count observations at each x value, optionally summing a numeric weight. Use `--geom col --y COLUMN` to draw one rectangle per supplied height. Both run in Java with a tab-separated table or gzip input. For the other native plots see [Native layers](NATIVE.md). For a general layered specification or PDF see [Original ggplot2](ORIGINAL.md).

## Draw the published P073 profile

The [Figure 3a study](https://doi.org/10.1038/s41588-024-02019-8) covers 19 blood cell types. Each cell type has up to five bins for the number of independent splicing QTLs per gene. The [authors’ script](https://github.com/boxiangliulab/AIDA_phase1_sQTL/blob/81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure3/Figure3A.R) combines a normalized stack with a second axis. This example uses the [published figure measurements](P073-PLOTTED-COUNTS.tsv), with one row per positive bin. Run from the repository root with a local JAR. Use a new output path each time.

```sh
awk -F '\t' 'NR == 1 || $3 > 0' docs/literature/ggplot2/P073-PLOTTED-COUNTS.tsv > figure.tsv
java -jar omicsmatic.jar ggplot2 render --input figure.tsv \
  --geom bar --weight count --x cell --x-order appearance \
  --fill category --fill-levels '1,2,3,4,>=5' \
  --fill-values '#ADD8E6,#BFEFFF,#B2DFEE,#9AC0CD,#68838B' \
  --position fill --total-points true --total-label 'Number of sGenes' \
  --total-breaks 0,300,600,900,1200,1500 --x-label 'Cell type' \
  --y-label 'Proportion of sGenes' --fill-label 'Independent sQTLs' \
  --title 'Independent sQTLs by blood cell type' --width 1200 --height 680 --out figure-bars
```

To draw the workbook profile, filter on the seventh column with `NR == 1 || $7 > 0`, use `--weight workbook_count` and choose a new output directory. On Windows, PowerShell 7 can prepare the same two tables.

```powershell
$source = Import-Csv -LiteralPath 'docs/literature/ggplot2/P073-PLOTTED-COUNTS.tsv' -Delimiter "`t"
$source | Where-Object { [int]$_.count -gt 0 } | Export-Csv -LiteralPath 'figure.tsv' -Delimiter "`t" -Encoding utf8NoBOM
$source | Where-Object { [int]$_.workbook_count -gt 0 } | Export-Csv -LiteralPath 'workbook.tsv' -Delimiter "`t" -Encoding utf8NoBOM
```

**Keep the three sources separate.** The same gene can contribute to multiple cell types.

| Source | Sum across cell types | Positive bins | Interpretation |
| --- | ---: | ---: | --- |
| Printed Figure 3a | 12,154 | 88 | Reconstructed from the published PDF |
| Source Data 1 | 11,480 | 87 | Distinct cell-type/gene pairs after splitting gene labels |
| Supplementary Table 4 | 10,717 | — | Per-cell totals only |

Only 50 of the 95 bin counts agree between figure and workbook. Source Data 1 has 11,577 rows and 13,961 expanded assignments. Matching the workbook reader’s whitespace handling removes one trailing space from the supplementary label `GZMKhi CD8+ T`. The authors’ 15,106 internal records are unavailable. The [source comparison](PUBLIC-FIGURES.md) documents the earlier PDF measurements. The new validation checks the archived PDF digest and uses those measurements, without remeasuring or inferring gene identities. The catalog’s original P073 box plot observation remains unchanged.

## Read the layers

* `bars.tsv` records the original x position, displayed level, group, panel, raw segment value, input row count, positioned bounds and colours. A supplied height retains its input row index. Aggregated counts have no single input index. `layer.tsv` retains the shared schema.
* `--position stack` is the default. Positive and negative values accumulate separately. Use `fill` to scale the two stacks separately, `dodge` to put groups side by side or `identity` to preserve overlapping coordinates. Use `--reverse-stack true` for stack or fill. Set a positive `--bar-width` in x units to override automatic width. Numeric x uses double precision. For ordered categories use `--x-levels` or `--x-order appearance`.
* For bar counts, `prop` divides each count by the sum of absolute counts across x within the same panel and group. Read `ymax - ymin` for the visible segment height. The count and prop fields are undefined for col. Missing weights contribute zero while their bins remain. Missing numeric x values are removed before counting. Check `WARNINGS.md` for exclusions, undefined proportions or labels omitted for lack of space.
* `--bar-labels true` prints raw values where they fit. `--total-points true` requires fill positioning, nonnegative segment values and a positive maximum total. The common multiplier equals the largest panel and x total times `--total-headroom` (default 1.10, minimum 1). `layer-2.tsv` records one point per occupied panel and x. Its y equals total divided by multiplier. Right-axis breaks are in original units. Set `--total-colour` to change the default red.
* Supported plots are vertical with fixed identity scales. Use explicit categories for missing factor values and complete coordinates for col. Transforms, censoring limits and within-group changes of count aesthetics are rejected. With `--stat-version 3.4.2`, zero-total fill segments export NA coordinates and are omitted from the image. The 4.0.3 rule retains unscaled heights when the absolute total is at most the square root of machine epsilon.

**SKIP3** means a prerequisite is missing. Restore the indicated file before retrying. **FAIL2** means an invalid request or failed calculation. Read the terminal and any `WARNINGS.md`, correct the columns, options or data, then retry in a new destination. Failed runs provide no usable plot.

## Check the implementation

The [verifier](../../../tools/literature/ggplot2/bars_verify.py) checks the [public archive](PUBLIC-FIGURE-REFERENCES.json), recounts the workbooks, and runs the [direct R comparison](../../../tools/literature/ggplot2/bars_reference.R). Use Python 3.11 with openpyxl, an R installation and separate ggplot2 library directories. The inputs and output paths below are local.

```sh
python -B tools/literature/ggplot2/bars_verify.py --jar omicsmatic.jar \
  --archive public-figure-inputs.zip --lib342 rlibraries/3.4.2 --lib403 rlibraries/4.0.3 --out new-validation
```

For each release, six study plots test expanded observations, weighted counts and supplied heights against both sources. Eight controls cover signed and repeated heights, reverse fill, identity, dodge, facets, numeric counts, missing weights and tiny or zero denominators. Each release matched 719 rows and 6,893 fields in original row order. Maximum absolute error was below 2.28 × 10⁻¹³. Status, identifiers, missing values and specified colours matched exactly. The four historical R layer digests matched for each release after LF normalization. The three Java encodings produced identical PNGs for each source on the same machine. Device typography and pixel equality to R are outside this comparison.

The local reference used R 4.6.1. The 4.0.3 source was unchanged. To load 3.4.2 on this R version, the two comparisons against 3.3 and 3.5 in `R/backports.R` used quoted version strings. The package checksum list was updated for that file. No statistical or rendering code was changed. The [validation record](BARS.json) includes these source hashes and the earlier independent digests. A compatible older R can use the unmodified 3.4.2 source.

See the upstream [bar and column documentation](https://ggplot2.tidyverse.org/reference/geom_bar.html) and [stacking rules](https://ggplot2.tidyverse.org/reference/position_stack.html).
