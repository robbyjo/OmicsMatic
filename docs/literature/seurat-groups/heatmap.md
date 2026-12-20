# Plot grouped expression and accessibility in Java

Use `seurat-groups heatmap` on a single supplied log-normalized data layer and the cell annotations for your analysis. It calculates [AverageExpression](https://satijalab.org/seurat/reference/averageexpression) means, transforms each row for display and writes an SVG and tables. No R installation is needed to produce a plot.

**Check the selected cells and annotation order first.** Subset the input before running. The command preserves original group labels, including underscores. Use `--levels` to reproduce factor order. Read `WARNINGS.md` before interpreting a panel. For P094 the original processed matrix was unavailable, and the positional scaling is inferred.

## Inputs and commands

Use the [group input formats](README.md#run-a-grouped-analysis) for dense TSV or column-sorted Matrix Market, cell metadata, optional levels and gzip handling. Supply one complete grouping field with at least two observed groups. For Matrix Market add `--genes genes.tsv` and verify that metadata order matches matrix columns. The feature header is `gene` even for accessibility peaks. Each input value contributes `expm1(value)` to the arithmetic mean for that feature and group, including implicit zeros. Do not pass scaled scores or a table of means as the assay layer.

```sh
java -jar omicsmatic.jar seurat-groups heatmap --profile heart --matrix panel.tsv --cells cells.tsv --group-by cell.types --levels types.tsv --markers genes.tsv --out heart --no-config --no-log
java -jar omicsmatic.jar seurat-groups heatmap --profile positional --matrix atac.mtx.gz --genes peaks.tsv --cells cells.tsv --group-by secondary_type --markers regional.tsv --out regional --no-config --no-log
java -jar omicsmatic.jar seurat-groups heatmap --profile granular --matrix atac.mtx.gz --genes peaks.tsv --cells cells.tsv --group-by specific --markers granular.tsv --out granular --no-config --no-log
```

### Heart profile

Supply unique `gene` identifiers in the desired top-to-bottom display order. In `types.tsv` list `field` and `level` in column order. For example, list five rows with field `cell.types` and the five panel 3d labels below. The [heart study notebook](https://github.com/rmauron/HDCA_heart_dev/blob/3f5eef2ddd2d590542529b40775e6b86d3979951/code/01_scRNA/02_Deep_Level_Analysis/02_1_HDCA_heart_cardiomyocyte_analysis.Rmd#L570-L682) selects clusters before grouping by cell type.

| Panel | `clusters_subset_split` | Cell types from left to right | Genes from top to bottom |
| --- | --- | --- | --- |
| 3d | 19-2, 19-1, 12, 9, 14 | SAN_CM, AVN_CM, Cond_aCM, Left_aCM, Right_aCM | SHOX2, PRRX1, TBX18, ZNF385B, TENM2, TENM3, TENM4, GDF10, SLIT2 |
| 3e | 18, 4-2, 4-1, 6 | AVB-BB_CM, PF_CM, TsPF_CM, vCM_4 | RCAN1, IRX1, IRX2, IRX5, BRINP3, SEMA3A, IRX3, CSMD1, PLXNA4 |

For each marker with group means x and n observed groups, divide by `sqrt(sum(x²)/(n−1))` without centering, as in [R scale](https://stat.ethz.ch/R-manual/R-devel/library/base/html/scale.html). The group means have equal weight. A row of zeros produces NaN scores and gray tiles. A panel with no finite scores fails. The plot uses 25 shades of red over the panel's range. The authors used a continuous ggplot gradient through those colors. Compare numerical scores across implementations using the tables.

### Positional and granular profiles

Export `gene`, `cluster`, `p_val_adj` and `avg_log2FC` in the original marker file order. Use the actual identifier in `gene`. The `X` column can contain auto-suffixed row names. The [facial atlas notebook](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/multiome/Part3_DARs_SNPs_Motifs_in_multiom.ipynb) uses the ATAC data layer of the processed subset.

1. Keep adjusted P below 0.05 and average log2 fold change above 1. Exclude literal `NA` statistics with a warning. Use the first 10 qualifying rows per cluster for positional or 30 for granular. A gene can occur once per cluster. Clusters follow the supplied order or UTF-8 byte order. Set levels to preserve the intended first match for shared markers.
2. Read `memberships.tsv` for all selected memberships. Source rows count data records from one. The first cluster for a marker supplies its row assignment. Only one copy enters `features.tsv` and the matrix.
3. Center each marker across groups and divide by its sample standard deviation. Constant rows become zero. This rule is explicit for granular in notebook cell 581 (zero-based). The definition of the positional matrix `mat_z` is missing, so that profile explicitly warns when applying the same rule.
4. Cluster columns using one minus the Pearson correlation and Ward.D2. Group the markers by the first column order and sort within each block by decreasing score in the assigned group. Stable ties keep feature order. If a column is constant, correlation is undefined and clustering stops. The positional plot clusters the reordered columns again. The granular plot retains its first column order.
5. Positional labels appear on the first row of each block. Granular labels use the middle row, rounding up. Breaks run from −1 to zero to 9 (positional) or 7 (granular), with 50 blue-to-white bins and 50 white-to-red bins. Only display colors saturate. The SVG shows the ordered matrix, labels and gaps. It omits tree graphics and annotation strips.

**Positional annotation warning.** Notebook cell 565 attaches the unpermuted assignments to reordered rows. The plot labels use the permuted assignments. Compare `assigned` with `notebook_annotation` in `rows.tsv` before using either. The SVG uses the ordered labels.

## Review the result

* `groups.tsv` and `averages.tsv` show cell counts, labels and linear group means before display scaling.
* `columns.tsv` compares input, first clustering and display order. `rows.tsv` lists the original index, assignment, displayed label and gaps. `heatmap.tsv` contains the numerical scores in the exact order of `heatmap.svg`.
* **SKIP3** means an input is unavailable. Restore the indicated file. **FAIL2** means the input or calculation needs attention. Check marker IDs, numeric ranges, duplicate rows, missing annotations, group order and whether columns have sufficient variation for a correlation. See `analysis-status.json` and retry in a new directory. Both outcomes withhold analysis tables and the plot.

## Validation

The [heart analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/) check used the authors' deposited 22,809-cell object. Java and independent R calculations on 4,223 and 2,449 selected cells agreed on 81 means to within 1.5 × 10⁻¹⁴ and 81 uncentered scores to within 1.5 × 10⁻¹⁵. The two plots use the study's marker and group orders.

The [facial atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649600/) check recovered 24 visible marker rows across four printed previews. Eight `X` fields differed from `gene`. The selected heads agreed with the six printed identifiers for each profile. These previews provide no group mean measurements. Independent R controls on artificial matrices checked 40 and 120 memberships, 39 and 119 distinct rows, both column orders, row scores, labels and gaps. The original processed accessibility matrix and complete marker tables remain unverified.

Use Python 3.11+, R with Matrix, Java and a fresh output directory. Obtain the [cardiomyocyte object](https://data.mendeley.com/datasets/w65jtfsvpr/1), [heart R Markdown](https://raw.githubusercontent.com/rmauron/HDCA_heart_dev/3f5eef2ddd2d590542529b40775e6b86d3979951/code/01_scRNA/02_Deep_Level_Analysis/02_1_HDCA_heart_cardiomyocyte_analysis.Rmd) and [facial atlas notebook](https://raw.githubusercontent.com/TBouderlique/human_face_development/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/multiome/Part3_DARs_SNPs_Motifs_in_multiom.ipynb). The [verifier](../../../tools/literature/seurat-groups/check_heatmap.py) checks the three SHA-256 values before invoking either R script. Keep the extracted matrices in private working storage.

```sh
python -I -B -X utf8 tools/literature/seurat-groups/check_heatmap.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --heart cardiomyocytes02.rds --script P160.Rmd --notebook P094.ipynb --out checks
```
