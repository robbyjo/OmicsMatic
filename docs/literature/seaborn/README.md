# Seaborn for omics plots

OmicsMatic supports six native Java plotting commands and a version-checked adapter to historical Python seaborn. Both routes export a figure and the numbers plotted. Start with the operation that matches your input.

| What you have | Command | Numerical output |
| --- | --- | --- |
| Coordinates or principal component scores | `seaborn scatterplot` | Points by group |
| Paired measurements such as animal age and cell-type proportion | `seaborn regplot` | Points, least-squares line and optionally pointwise bootstrap bounds |
| Measurements to compare across groups or panels | `seaborn kdeplot` | Gaussian density on each evaluation grid |
| Expected and observed quantiles, already calculated | `seaborn qqplot` | Quantile pairs and identity reference line |
| Labelled matrix | `seaborn heatmap` | Displayed cell values, row and column orders |
| Labelled matrix for hierarchical clustering | `seaborn clustermap` | Displayed matrix, input-index maps and linkage trees |
| A plot requiring Python seaborn 0.11.1, 0.11.2 or 0.12.2 | `seaborn original` | Historical PNG and underlying Matplotlib artist data |

For examples and options, see the [native coordinate guide](NATIVE-XY.md), [native matrix guide](HEATMAP.md) and [original Python guide](ORIGINAL.md). Run `omicsmatic seaborn --help` for command syntax.

**Validation.** Seven native coordinate comparisons checked 14,440 values against seaborn artists. Twenty-three matrix profiles checked 15,550 cell values and colors plus 2,622 dendrogram merges. The original adapter matched all 39 reference PNGs byte for byte and reproduced 34,179 numerical values exactly across the three pinned versions. The build passed 14 focused Java tests. [Coordinate comparison](NATIVE-XY-COMPARISON.json) · [Matrix comparison](HEATMAP-COMPARISON.json) · [Original comparison](ORIGINAL-COMPARISON.json) · [Build](BUILD.json)

**Paper coverage.** Six catalog papers mention seaborn. Their evidence ranges from a specific plotting call with recoverable data to a version in an environment declaration. The paper guide lists the available figures, inputs, comparisons and limitations for each. [Paper roles and recovery](PAPERS.md)

**If a run is skipped or fails.** Read the message on stderr and the output directory’s `WARNINGS.md`. Exit 3 identifies a missing prerequisite. Restore the input or configure a compatible upstream Python and retry in a new directory. Exit 2 identifies an unsuccessful analysis. Correct the reported input, configuration or numerical error before retrying. A completed plot may also carry warnings about excluded observations or singular groups. Inspect its numerical tables before interpreting it.
