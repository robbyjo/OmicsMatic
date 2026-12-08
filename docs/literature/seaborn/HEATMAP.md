# Native heatmaps and hierarchical clustering

`seaborn heatmap` draws a labelled numeric matrix in input order. `seaborn clustermap` clusters both axes by default using average linkage and Euclidean distances. In a matrix with participants as rows and metabolites as columns, the left dendrogram compares participant profiles and the top dendrogram compares metabolite profiles. The two trees are fitted independently to the same scaled input. [Original heatmap](https://seaborn.pydata.org/generated/seaborn.heatmap.html) · [Original clustermap](https://seaborn.pydata.org/generated/seaborn.clustermap.html)

```sh
omicsmatic seaborn clustermap --input metabolites.tsv --out metabolite-clusters
omicsmatic seaborn clustermap --input methylation.tsv --standard-scale column --out regional-ranges
omicsmatic seaborn heatmap --input scores.tsv --cmap RdBu_r --vmin -3 --vmax 3 --out scores
```

Supply a UTF-8 tab-separated matrix, optionally gzip compressed. Use the first column for row labels and the column headers for column labels. The upper-left header may be blank. Empty cells, `NA` and `NaN` denote missing observations. Repeated labels are preserved and flagged. Zero-based source positions in the order exports distinguish repeated labels.

| Option | Meaning |
| --- | --- |
| `--row-cluster`, `--col-cluster` | Pass `false` to keep the corresponding original order. These options apply to `clustermap`. |
| `--method` | `average` (default), `single`, `complete`, `weighted`, or `ward`. Ward requires Euclidean distances. |
| `--metric` | `euclidean` (default), `cityblock`, `cosine`, or `correlation`. Cosine needs nonzero profiles. Correlation also needs within-profile variation. |
| `--z-score row\|column` | Subtract each row or column mean and divide by its sample standard deviation (denominator n − 1). |
| `--standard-scale row\|column` | Subtract the row or column minimum and divide by its range. Use one scaling option per analysis. Both accept 0 for rows or 1 for columns. |
| `--cmap` | `rocket` (default), `mako`, `vlag`, `icefire`, `viridis`, `RdBu`, or `Blues`. Append `_r` to reverse the palette. |
| `--vmin`, `--vmax` | Set either color limit. Defaults are the finite minimum and maximum in the displayed matrix. Values outside the interval receive the appropriate endpoint color. |
| `--width`, `--height`, `--title` | PNG dimensions in pixels, 320–4096 on each axis, and an optional figure title. Defaults are 900 × 900. |

The output directory must be new. `matrix.tsv` preserves the displayed values and labels after scaling and ordering. `row-order.tsv` and `col-order.tsv` map each displayed position to its input position and label. The linkage tables have columns `left`, `right`, `height`, `count`. Leaves are zero-based input indices. With n leaves, the first merge is node n and later nodes are numbered consecutively. A disabled tree writes a header-only linkage file and an identity order.

**Check the warnings before interpreting clustering.** Missing or undefined scaled cells are masked white in an ordinary heatmap. A constant scaling group can produce missing cells. An enabled dendrogram needs finite distances and at least two observations on its axis. Restore missing values, change the scaling or metric, or disable the appropriate tree. The exact agglomeration stores n(n−1)/2 distances for each clustered axis. If the Java heap cannot accommodate them, the command reports the requirement. Dense plots sample axis labels for legibility. Use the order tables for complete labels and the matrix for every original value. A missing input yields `SKIP3`. Invalid arguments, an undefined tree or a failed render yield `FAIL2`. Select a fresh output directory after resolving the reported cause.

Native linkage follows the SciPy backend used by the qualified original implementation. It preserves nearest-neighbor-chain tie handling and stable distance sorting, and uses SciPy's minimum-spanning-tree traversal for single linkage. The optional Python fastcluster backend can resolve equal distances differently. The native PNG uses Java fonts and layout. Cell values, palette colors, branch lengths, cluster membership and axis ordering can be compared independently of those rendering differences. [SciPy linkage](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html) · [seaborn source](https://github.com/mwaskom/seaborn/blob/v0.12.2/seaborn/matrix.py) · [SciPy source](https://github.com/scipy/scipy/blob/v1.10.1/scipy/cluster/_hierarchy.pyx)

## Published study matrices

P014 supplied metabolomics intensities from 24 archaeological sites. The comparison uses the 25 feature labels printed in Figure S10 and two sensitivity panels of the 25 and 100 highest raw-variance features. All 25 printed labels fall outside the reconstructed raw-variance top 100. The S10 caption describes z-score normalization, while its displayed colorbar runs from 0 to 1. Its exact transform and clustering parameters are undocumented. The direct and packaged comparisons use the same reconstructed inputs, including mean aggregation of duplicate intensities and zero for absent values. P174 Table S8 supplied means for cases and controls across 598 differentially methylated regions. Its 598 × 2 cluster analysis describes group means. The 29 people in the published dendrogram include four predicted loss-of-function carriers, nine missense carriers and 16 controls. Its two main branches contain eight and 21 people. Reconstructing those branches requires the individual-level regional methylation values. [Paper evidence](PAPERS.md) · [P174 reference and restoration](../bwa-meth/STUDY-REFERENCES.json)

P157 Supplementary Figure 13 uses log-transformed counts for cell colors and untransformed counts for the printed numbers. The native figure displays the supplied color matrix. Its numeric export retains the values driving those colors. The study evidence tests the printed count and percentage annotations separately. [P157 evidence](PAPERS.md)

The comparison script reads the P174 generation-pinned `S8-region-statistics.tsv` as `inputs/s8.tsv` and the three P014 derived matrices as `inputs/source25.tsv`, `inputs/proteomics.tsv` and `inputs/proteomics100.tsv`. Run `source` in the documented Python environment, then `compare` against the built JAR. Both commands take `--work DIRECTORY`. The compare command also takes `--jar FILE`. Each creates a new output directory. [Verifier](../../../tools/literature/seaborn/heatmap_compare.py) · [Scientific comparison](HEATMAP-COMPARISON.json)

The scientific tables, upstream reference figures and native plots for 17 measured-data profiles are retained on the authorized Linux host in `$HOME/.local/share/omicsmatic/seaborn/heatmaps/study-plots-37651b8c8a101133.tar.gz`. Verify SHA-256 against the [custody receipt](HEATMAP-RETENTION.json) before extracting into a new private directory. The associated member inventory is `study-plots-37651b8c8a101133.tar.members.json` in the same location.
