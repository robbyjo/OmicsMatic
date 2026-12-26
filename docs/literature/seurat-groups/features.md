# Choosing variable genes across RNA datasets

[Run batch VST on QC exports](vst-batch.md) for version-specific Seurat 5.1.0 or 5.6.0 standardization and a shared panel. The single-layer default remains 5.6.0.

Use `seurat-groups vst` on a sparse RNA count matrix to get a ranked list of genes for one dataset. Use `seurat-groups integration-features` to choose shared genes from two or more ranked datasets. Both run with Java 17 or later.

**Check the cutoff before interpreting a gene list.** On one PBMC partition, tiny differences in the Java LOESS trend replaced CPSF2 with RASGEF1B at position 2,000. In the combined three-dataset list, Java retained 1,994 of 2,000 integration features. Using original ranks or the optional R trend recovered all 2,000 in the same order. To compare against Seurat, supply `--rscript PATH` with the same R build used in the reference. Java still computes the sparse moments, standardized variances, clipping and ranks. Only the trend uses R. Already have the original rankings? Supply those directly to the second command.

## Where these steps occur

| Study | Reported step | Operation supported here |
| --- | --- | --- |
| [P010](https://doi.org/10.1038/s41586-025-09873-4) and [P093](https://doi.org/10.1038/s41588-024-01993-3) | VST selection of 2,000 variable genes | Single RNA counts layer |
| [P031](https://doi.org/10.1038/s41586-025-09829-8) | Variable genes by VST, then 2,000 integration features | Both commands, with the version limits below |
| [P096](https://doi.org/10.1038/s41588-024-01990-6) | Integration feature selection after SCTransform | Supply measured genes and ranks from the original preprocessing |

The reference is Seurat 5.6.0, including [FindVariableFeatures](https://satijalab.org/seurat/reference/findvariablefeatures) and [SelectIntegrationFeatures](https://satijalab.org/seurat/reference/selectintegrationfeatures). P031 used an older release. These tests use public control matrices. Replicating historical versions, preprocessing the study cohorts, SCTransform, anchor finding and expression integration remain outside this comparison.

## Rank genes in one dataset

Use nonnegative integer UMI counts, genes in rows, cells in columns and one-based Matrix Market coordinates. Provide headerless UTF-8 feature and barcode files in exactly that row and column order. The first field holds each unique ID. Optional feature columns are display name and modality. Use `--feature-type "Gene Expression"` to select RNA from a mixed file with all three columns. Keep IDs consistent across all datasets.

```sh
java -jar omicsmatic.jar seurat-groups vst --matrix original/part1/matrix.mtx --genes original/part1/genes.tsv --cells original/part1/cells.tsv --nfeatures 2000 --out part1
java -jar omicsmatic.jar seurat-groups vst --matrix original/part1/matrix.mtx --genes original/part1/genes.tsv --cells original/part1/cells.tsv --rscript /usr/bin/Rscript --out part1-r
```

The example inputs come from the reference procedure below. Use the path to your own Rscript executable in the second command. Repeat with part2 and part3, using one trend method consistently. Neither method downloads software. The R option requires base R with stats and a writable temporary directory. It passes only nonconstant means and variances as doubles to a local script. The manifest records hashes and the reported R version. Set `--timeout` in seconds for R, default 600.

* `statistics.tsv` preserves every input feature retained by the modality filter. It includes the mean, sample variance, expected variance, standardized variance and one-based rank. Unselected ranks are `NA`. Constant features have zero expected and standardized variances.
* `features.tsv` lists the selected IDs in order. Keep the complete statistics file for integration.
* The default `--span 0.3` fits a local quadratic of log10 variance against log10 mean using the nonconstant genes. The Java implementation uses an interpolated one-dimensional [LOESS surface](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/loess.control.html). The default `--clip auto` caps positive standardized counts at the square root of the number of cells. A positive numeric cap overrides it. Negative deviations are left intact.
* Implicit zeros contribute to the moments and scores. The sparse calculation revisits near ties and the cutoff region using Seurat's older arithmetic. Equal final scores retain input order. The matrix is sorted in chunks and then held in compressed columns with a limit of 100 million stored entries. Check memory for larger inputs.
* The Java fit limits the local polynomial rank when too few distinct positively weighted means occur. R can retain unstable directions for repeated means, so the difference can exceed ordinary rounding. Inspect singular-fit warnings and compare against the original software on your data.

## Select shared features

Save the following tab-separated file as `datasets.tsv`. Relative paths resolve beside that file.

```tsv
dataset	statistics
first	part1/statistics.tsv
second	part2/statistics.tsv
third	part3/statistics.tsv
```

```sh
java -jar omicsmatic.jar seurat-groups integration-features --datasets datasets.tsv --nfeatures 2000 --out shared
```

Each table must contain `feature` and `rank`. Give all measured genes exactly once. Use consecutive ranks starting at 1 for variable genes. Keep unranked genes with `NA`. Omission means a gene was unmeasured and makes it ineligible. If using externally generated ranks, preserve the assay-specific gene universe.

`candidates.tsv` reports all genes ranked at least once, the number of datasets measuring and ranking each, the median of its positive ranks and its selection status. A gene measured everywhere is eligible. Frequency determines the cutoff. Genes above it are ordered together by median rank. Genes exactly at it are ordered separately by median rank to fill the remaining places. Equal medians keep the earlier frequency and identifier order. The reference uses C collation and ASCII identifiers. For non-ASCII IDs, compare collation with a UTF-8 character locale. Changing the target size can also reorder the list. Use the resulting `features.tsv` as a ranked list for the next processing step.

## Warnings and recovery

Check `analysis-status.json`, `manifest.yaml` and any `WARNINGS.md` in each new output directory.

* **SKIP3** means a prerequisite was unavailable. Restore the indicated input or executable. If installation is unavailable, skip the requested R analysis. Rerun explicitly without `--rscript` only if accepting Java trend differences.
* **FAIL2** indicates a failed calculation or invalid input. Check dimensions, count scale, modality labels, unique IDs, consecutive ranks and the span. Check R diagnostics if requested. Use a new output directory after correction. Neither failed nor skipped analyses publish selection tables.
* **Completed with warnings** may include summed duplicate coordinates, empty cells, unstable fits, lost candidates or a target larger than the available list. Review the affected data and thresholds before interpreting ranks.

## Repeat the comparison

Use a private working folder with a copy of the executable. Install Seurat 5.6.0, SeuratObject 5.4.0, Matrix 1.7-5 and digest for the reference step. The tested R version was 4.6.1 on Windows. The [Seurat source](https://github.com/satijalab/seurat/tree/75dfa8603befe31505e6287d32dc86c607732bd6/R) and the [recorded checksums and results](FEATURES.json) identify this profile. Extract `SoupX/data/PBMC_sc.RData` from the [SoupX 1.6.2 archive](https://cran.r-project.org/src/contrib/Archive/SoupX/SoupX_1.6.2.tar.gz) or the [CRAN release](https://cran.r-project.org/src/contrib/SoupX_1.6.2.tar.gz). Check the archive and member digests before loading the file.

Run the [R reference generator](../../../tools/literature/seurat-groups/features.R) and [Python checker](../../../tools/literature/seurat-groups/features.py) from the checkout with fresh output directories. Adjust paths for your installation.

```sh
Rscript --vanilla tools/literature/seurat-groups/features.R SoupX/data/PBMC_sc.RData original
python3 tools/literature/seurat-groups/features.py --jar omicsmatic.jar --reference original --rscript /usr/bin/Rscript --out compared
```

The generator runs sparse VST and checks the same results through the Assay5 method using one thread. Reversible keys protect 15 identifiers containing reserved characters during object creation. It also checks Seurat's selection on three disjoint cell partitions with deliberately different measured genes, plus four small lists designed to test tied ranks and an absent feature.

| Case | Gene rows | Cells | Shared with Java | Positions changed in Java |
| --- | ---: | ---: | ---: | ---: |
| SoupX PBMC | 33,694 | 2,170 | 2,000 of 2,000 | 379 |
| Partition 1 | 32,229 | 724 | 2,000 of 2,000 | 571 |
| Partition 2 | 32,229 | 723 | 2,000 of 2,000 | 693 |
| Partition 3 | 32,229 | 723 | 1,999 of 2,000 | 512 |
| SeuratObject pbmc_small | 230 | 80 | 40 of 40 | 0 |
| pbmc_small with span 0.6 and clip 1.5 | 230 | 80 | 60 of 60 | 0 |

Java matched all means and sample variances exactly. The optional R fit matched every numeric value and all 8,100 selected ranks in these controls. In the joint list, 1,196 of the 2,000 positions differed with Java trends. These partitions and parameter choices reuse observations. They measure software behavior and provide no estimate of biological accuracy.

Read `compared/comparison.json` for differences in membership, order and numerical values. The checker requires exact numeric agreement and ordering when the R option is used. It reports native rank differences even when the numeric tolerance passes. Without `--rscript`, the checker measures only Java and the supplied rankings. If the original environment cannot be installed, mark the comparison as skipped.
