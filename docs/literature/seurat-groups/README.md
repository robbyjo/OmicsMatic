# Seurat group summaries in Java

[Calculate variance-weighted PCA scores](pca.md) from scaled expression or integrated SCT residuals. Pass the selected columns directly to Java UMAP.

[Check raw counts and filter cells](qc.md) per sample. Compare ERCC handling before selecting variable features.

[Choose variable genes and integration features](features.md) from sparse RNA counts or supplied per-dataset ranks.

For paired embeddings use [weighted nearest neighbors](wnn.md). The WNN command consumes two reductions and produces directed neighbors and two sparse graphs.

Use `seurat-groups` to sum counts, calculate group means or plot detection and expression. It also [renders grouped heatmaps](heatmap.md) for expression or accessibility. It accepts one supplied assay layer. It does not infer cell types, merge objects or normalize counts. The commands need no R installation.

[AggregateExpression](https://satijalab.org/seurat/reference/aggregateexpression) supplies the donor profiles for P187. [AverageExpression](https://satijalab.org/seurat/reference/averageexpression) supports expression summaries such as those used in [P094](https://doi.org/10.1038/s41588-026-02748-y) and [P160](https://doi.org/10.1038/s41588-025-02352-6). [DotPlot](https://satijalab.org/seurat/reference/dotplot) is the basis of the P200 inner-ear panel. The [Seurat 5.6.0 grouping](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/R/utilities.R) and [5.3.1 plot](https://github.com/satijalab/seurat/blob/ca0ab0f9dd6863fac4a6af87280d48c8f9cc9b95/R/visualization.R#L4450-L4663) sources define the calculations. See [module scoring](../seurat-module/README.md) for a different operation.

## Run a grouped analysis

Replace the JAR path with your build and use a fresh directory for each command. Tables are tab separated. Input files may use the `.gz` suffix.

```sh
java -jar omicsmatic.jar seurat-groups aggregate --matrix counts.mtx --genes genes.tsv --cells cells.tsv --group-by cell_type,donor --out sums
java -jar omicsmatic.jar seurat-groups average --layer data --matrix normalized.tsv.gz --cells cells.tsv --group-by cell_type --out means
java -jar omicsmatic.jar seurat-groups dotplot --matrix normalized.tsv.gz --cells cells.tsv --group-by cell_type --features markers.tsv --out plot
```

- **Dense input** starts with `gene` followed by unique cell IDs. Match one row per gene and every column to the metadata by cell ID.
- **Sparse input** uses a general coordinate Matrix Market file plus `--genes`, a table with a `gene` column in matrix row order. List one metadata row per matrix column in exactly the same order. Matrix Market contains no cell identifiers to verify that mapping. Sort triplets by increasing column, use 1-based coordinates and consolidate duplicate entries. Within a column the row order is arbitrary. Implicit zeros contribute to denominators.
- **Metadata** contains `cell` and the exact fields supplied to `--group-by`. Use a single annotation field for plots. For a joint panel create the combined label explicitly. For pseudobulk, missing grouping values marked `NA` exclude those cells with a warning. Supply complete group annotations for plots. Avoid surrounding whitespace. The optional `--features` file selects genes and their output order using a `gene` column.
- **Group order** defaults to UTF-8 byte order for text. Use `--levels` with columns `field` and `level` to preserve factor order or numeric order, especially for donors such as 2 and 10. List each level once, in order. Supply all observed levels for each field you specify. The last group field varies fastest. Only observed combinations appear. Constant grouping variables are ignored for sums and averages unless extra factor levels were declared. If no grouping variable remains, the result has a single `all` column.
- **Names** for pseudobulk follow Seurat's underscore replacement and leading `g` convention. Check `groups.tsv` for original labels and cell counts. Pseudobulk refuses colons and ambiguous renamed columns. Dot plots use the original labels. Order of rows in `dots.tsv` follows the displayed group levels and feature order. Join by gene and group when comparing with R.

### Try a three-cell example

Save each block as a tab-separated file. In `cells.tsv`, group two cells together and leave the third in its own group.

```tsv
cell	cell_type
c1	A
c2	A
c3	B
```

Use these log-normalized values in `normalized.tsv`.

```tsv
gene	c1	c2	c3
G1	0	1.0986122886681098	0.6931471805599453
G2	0	0	1.3862943611198906
```

```sh
java -jar omicsmatic.jar seurat-groups average --matrix normalized.tsv --cells cells.tsv --group-by cell_type --out example
```

Open `example/averages.tsv`. For G1 the two cells in A contribute 0 and 2 on the linear scale. Their mean is 1, the same as B. G2 has means of 0 and 3 respectively.

### Outputs and scale

**aggregate** writes `counts.tsv`. Each value sums counts from the cells of one group. There is no minimum group size. Fractional counts generate a warning. **average** writes `averages.tsv`. For the default `--layer data`, the command applies expm1 to each log-normalized value before averaging over cells. For `--layer counts` or `--layer scale.data`, it averages the supplied values directly. Both commands implement the matrix result, equivalent to `return.seurat = FALSE`.

**dotplot** writes `dots.tsv` and `dotplot.svg`. The size represents the percentage of cells above zero. The color represents log1p of the average linear expression, standardized within each gene across groups using the sample standard deviation and clipped to the requested limits. `--scale false` keeps log1p means. A single group also disables scaling. A scaled constant is NaN and appears gray. Scaling across very few groups can exaggerate small differences. Inspect the numeric table, especially when small radii make a nonzero fraction hard to see. The SVG has an independent layout and legend. Split color schemes, identity clustering, multiple assays and Seurat object construction are outside this command.

`--dot-min` is a fraction. Values below it become NA. `--scale-min` and `--scale-max` are percentages applied after thresholding. As in the tested Seurat version, a missing percentage cannot be combined with subsequent size clipping. Remove both size limits or set `--dot-min 0`. `--scale-by radius` is the default. Use `--scale-by size` for area scaling.

**SKIP3 (exit 3)** means a file is missing. Restore it before retrying. **FAIL2 (exit 2)** means an input, option or computation needs correction. Read the diagnostic and `WARNINGS.md` when present. Use a new output path. Failed and skipped analyses withhold result tables. Successful runs record input and output hashes in `manifest.yaml`.

## Validation and limits

### P094 accessibility heatmaps

In the [facial atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649600/), the accessibility plots use a different assay from the SCT expression calls in the same [analysis notebook](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/multiome/Part3_DARs_SNPs_Motifs_in_multiom.ipynb). For accessibility, export the ATAC `data` layer of `atac_subset_motifs.rds`. Use `average --layer data` and supply a peak list in the `gene` column of `--features`.

- For the positional analysis, set `--group-by secondary_type` and use the first ten qualifying rows per cluster in the authors' original marker-table order.
- For the granular analysis, set `--group-by specific` and take the first thirty qualifying rows per cluster from the granular marker table.
- Both selections require adjusted P below 0.05 and average log2 fold change above 1. When a peak appears in several clusters, request it once and retain a separate table of cluster memberships.

The average command stops at group means. The [heatmap profiles](heatmap.md) select markers, calculate scores and apply the display order. The positional scaling is inferred. Check the annotation warning. The authors' code archive does not include the processed object. The [Dryad deposit](https://doi.org/10.5061/dryad.7m0cfxq8t) describes count matrices. Validation against the original processed accessibility data and marker tables remains open.

### P160 developing heart comparison

The [heart atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/) and the [cardiomyocyte notebook](https://github.com/rmauron/HDCA_heart_dev/blob/3f5eef2ddd2d590542529b40775e6b86d3979951/code/01_scRNA/02_Deep_Level_Analysis/02_1_HDCA_heart_cardiomyocyte_analysis.Rmd#L570-L682) specify two marker panels for Figure 3. We checked the RNA means before the authors' separate uncentered scaling for display. The deposited object contains 22,809 cells. For each panel, select the indicated `clusters_subset_split` entries, then use `average --layer data --group-by cell.types` with the original annotations and log-normalized expression. Do not regroup by cluster ID.

| Panel | Selected clusters | Cells | Types | Markers | Means |
| --- | --- | ---: | ---: | ---: | ---: |
| 3d | 19-2, 19-1, 12, 9, 14 | 4,223 | 5 | 9 | 45 |
| 3e | 18, 4-2, 4-1, 6 | 2,449 | 4 | 9 | 36 |

Both Java packages agreed on all 81 means with Seurat 5.6.0 and a replay of the [study versions](https://github.com/rmauron/HDCA_heart_dev/blob/3f5eef2ddd2d590542529b40775e6b86d3979951/environments/renv.lock) to within 7.2e-15 absolute error. The same means agreed with a separate direct calculation within 1.5e-14. The older averaging routines preserve underscores in these labels. For example, join the historical `AVB-BB_CM` to the modern `AVB-BB-CM` through the original `cell.types` field in `groups.tsv`. That comparison covers panel means. The [heart profile](heatmap.md) separately checks all 81 uncentered scores against R. Other parts of the historical environment, clustering and figure rendering remain unverified.

### P187 liver donor profiles

The [liver study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) sums counts by donor and cell type before eQTL analysis. Use `aggregate --group-by cell_type,donor --liver-filter true`. The full matrix retains B cells. The filter excludes them and considers Hepatocytes, LSEC, Mesenchymal, Kupffer, NK-T and Cholangiocytes separately. In each of those types, a gene must have at least 10 counts in each of at least 10 donors. Inspect the number of qualifying donors and the decision in `eligibility.tsv`. For each eligible gene and type, `filtered.tsv` includes every observed donor, even if that donor's sum is zero. **Do not remove profiles for having fewer than 10 nuclei.** Eight such profiles contributed to the comparison. Partial panels trigger a warning.

**Confirm the assay before interpreting the filter.** The [public object](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296875) contains a `dXbg` assay and no assay named `RNA`. The paper describes ambient RNA correction without naming the exact count layer used at the eQTL step. We selected the deposited `dXbg` counts and preserved all 217,603,359 fractional entries without rounding. An RNA assay name used internally to build the R comparison object does not change those values. This check does not establish the authors' historical assay, replicate DESeq2 normalization or inverse-normal transformation, fit FastQTL or validate eQTL associations.

The 68,398 nuclei and all 272 observed donor and cell-type groups matched [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx). The sheet contains 40 donors, including one without observations. One of the other 39 has no B cells. Excluding 1,030 B cells left 234 profiles across six types. Both packages matched Seurat 5.6.0 on 9,955,472 grouped values across 36,601 genes. All 219,606 gene-by-type eligibility decisions matched. The filter retained 54,488 gene-by-type combinations with 2,125,032 donor values. The largest absolute difference across all grouped and filtered counts was 9.09494702e-13.

### P200 inner-ear comparison

The [Ménière disease study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393102/) used Seurat 5.3.1 with processed human inner-ear annotations. [Figure 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13393102.2/gr4.webp) displays EYA4, EYA1, CYP26A1, CYP26C1 and LMO4 by cell type and stage. The [atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC10592453/) and [authors’ script](https://github.com/OtoBiologyLeiden/Human-Fetal-and-Adult-Inner-Ear-Atlas/blob/7c4b91fa8527e888e19ad77866353d12e4bf62a7/Generation%20of%20inner%20ear%20atlas.Rmd#L872-L879) describe the tissue data and cell classifications.

**The comparison uses stage alone.** The [GEO counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213796) lack the released display's per-cell annotations. The check applied Seurat LogNormalize at 10,000 to all 36,601 features before selecting the five genes. It included all 10,444 fetal week 7.5, 10,000 fetal week 9.2 and 3,348 adult barcodes. It did not infer classifications or apply additional quality filters. Fetal and adult tissue composition differs. The 15 combinations cannot recover the paper's 53 annotated groups or support claims of age effects. Obtain the original processed matrix, annotations and display settings from [gEAR](https://umgear.org/p?l=hIEOandInnerEar) or the authors before such a comparison.

### Tools for repeating the checks

Use R 4.6.1 with Seurat 5.6.0 and SeuratObject 5.4.0, Python 3.11 or later and the [comparison scripts](../../../tools/literature/seurat-groups). Run from the repository root in a private workspace. Replace the executable and JAR paths and supply new output directories. R and the study downloads are needed only for these external comparisons. If unavailable, skip the affected reference run. Keep individual-level inputs, matrices, logs and outputs private.

**PBMC and inner ear.** Use the original [GEO TAR file](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213796/suppl/GSE213796_RAW.tar) with SHA-256 `beef6a3437bdb3a511cebcaee0159457131f925fb8fe63303fd88f46f1aca03f`.

```sh
Rscript --vanilla tools/literature/seurat-groups/compare.R /path/to/java /path/to/omicsmatic.jar GSE213796_RAW.tar comparison
```

Inspect `checks.tsv`. The script calls the installed Seurat functions on [pbmc_small](https://satijalab.github.io/seurat-object/reference/pbmc_small.html) and the three atlas matrices. It compares 3,205 numerical values including sparse sums, means for three layers, single-level grouping, percentages, clipping and color scaling. It separately verifies the original missing-percentage failure. Both Java builds had exact agreement on grouped sums and detection percentages with a largest absolute difference below 6e-14 across all comparisons. The PBMC checks exercise the operation used by P094. Its original accessibility heatmaps remain unverified.

**Heart.** Download [Lázár and colleagues’ cardiomyocytes02.rds](https://data.mendeley.com/datasets/w65jtfsvpr/1) from the R_objects folder. The data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Also download the unmodified CRAN sources for [Seurat 4.3.0.1](https://cran.r-project.org/src/contrib/Archive/Seurat/Seurat_4.3.0.1.tar.gz) and [SeuratObject 4.1.3](https://cran.r-project.org/src/contrib/Archive/SeuratObject/SeuratObject_4.1.3.tar.gz).

```sh
Rscript --vanilla tools/literature/seurat-groups/heart.R /path/to/java /path/to/omicsmatic.jar cardiomyocytes02.rds heart Seurat_4.3.0.1.tar.gz SeuratObject_4.1.3.tar.gz
```

The script checks the object and both archives against pinned SHA-256 digests. It loads only the named averaging, grouping and data-access functions from those archives into a separate R environment. The remaining dependencies and class registrations come from the installed versions. Omit both archives to skip that comparison with a warning. Inspect `heart/heart-checks.tsv` for errors and `heart/heart-means.tsv` for panel means.

**Liver.** Use [the original Seurat object](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296875/suppl/GSE296875_allwells_RNA-ATAC-jointpass-UMI1000-harmonized_WNN_azimuth.rds) saved as `study.rds` with SHA-256 `6af74b7dbdd3839841f90cb7f3e47a3184b4dd3dd02242f6f3bdbd14533cfcab`. Verify the digest before deserializing. The original file is 8,534,583,098 bytes compressed and needs substantially more memory during preparation. Download [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx) as `mmc2.xlsx`. The extractor verifies its SHA-256.

```sh
python tools/literature/seurat-groups/liver_table.py mmc2.xlsx table.tsv
Rscript --vanilla tools/literature/seurat-groups/liver.R prepare study.rds table.tsv liver dXbg
java -Xmx2200m -jar omicsmatic.jar seurat-groups aggregate --matrix liver/counts.mtx --genes liver/genes.tsv --cells liver/cells.tsv --group-by cell_type,donor --liver-filter true --out pooled
Rscript --vanilla tools/literature/seurat-groups/liver.R check liver pooled
```

Inspect the aggregate `liver/liver-summary.tsv`. Keep other files in the private workspace. The reference builds a fresh Seurat object from the exact count matrix and grouping metadata. Temporary feature keys protect original names from rewriting during construction. All comparisons restore the original identifiers. The check requires exact matches for group membership, cell totals, both threshold decisions and the identities of all retained donor rows. It accepts an absolute count difference up to `1e-12 × max(1, |reference|)` to allow for floating-point summation. See `liver/liver-comparison.tsv` for the number of fractional entries, the number of values checked and the largest observed errors.
