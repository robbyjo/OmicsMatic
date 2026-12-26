# Seurat RNA count quality control

After checking the retained sample list, [select variable features and a shared panel](vst-batch.md) directly from `retained.tsv`. Compare the two ERCC policies before proceeding.

**Read `WARNINGS.md` before using the retained cells.** Confirm that the layer contains raw integer counts, that the mitochondrial prefix matches the annotation, and that your spike-in policy matches the study. Check `changed` in `cell-qc.tsv` before passing a matrix to normalization. This command runs locally in Java 17+ and requires no Seurat installation.

## Run a batch

Use a tab-separated manifest. File names resolve relative to the manifest. Give each sample a unique ID made of letters, digits, hyphens and underscores, starting with a letter or digit. Identify cells using both dataset and barcode. Barcodes can recur across datasets.

```text
dataset	file
GSM8121894	geo/GSM8121894_athero_human_1.txt.gz
GSM8121895	geo/GSM8121895_athero_human_2.txt.gz
```

```sh
java -jar omicsmatic-0.4.1.jar seurat-groups qc --samples samples.tsv \
  --profile r053 --spike-ins include --out with-controls --no-config --no-log
```

Every run evaluates both policies. Replace `include` with `exclude` and choose a new output path to export counts without the ERCC- rows. In place of the profile you can supply all four settings, for example `--min-features 300 --min-counts 50000 --max-counts 750000 --max-percent-mt 10`. These bounds are inclusive. Set `--mito-prefix` to a literal case-sensitive prefix, default `MT-`.

- **Dense** input contains one feature per row. Use a header starting with `feature`, `gene`, or an empty corner, then barcodes. An R table with only the quoted barcode headings and quoted row names is also accepted. Use unquoted decimal integers for counts. Each feature name is its own ID and symbol.
- **Matrix Market** input uses a tab-separated manifest with four columns `dataset`, `file`, `genes`, `cells`. Use one-based general coordinate records ordered by increasing column and then row. Each position can occur only once, even if zero. Integer and exactly integral real values are supported. Feature files have no header and one ID per row, optionally followed by a tab, a symbol and an optional third column of `Gene Expression`. Cell files contain one barcode per line without a header. Feature IDs must be unique. Symbols may repeat and are used for prefix matching. Split mixed modalities before running QC.
- Plain or gzip-compressed files are accepted. Use unique identifiers without whitespace or quotation marks, nonnegative 32-bit counts and per-cell sums below 2^53. Memory is proportional to positive entries in one sample plus feature and cell labels. Start a fresh output directory for each run.

## Read the results

`cell-qc.tsv` contains primary nCount_RNA, nFeature_RNA, percent.mt, keep and reason fields. It also reports the mitochondrial and ERCC counts and both alternative assessments. nFeature counts rows with positive expression. Percent mitochondrial is the mitochondrial sum divided by the selected total, multiplied by 100 before filtering. Exclusion removes rows with prefix `ERCC-` before computing both the count and feature thresholds. An endogenous symbol such as ERCC6L2 stays in the matrix. Zero selected depth yields NA and exclusion. Multiple reasons can apply to one cell. No matching mitochondrial features gives zero for positive-depth cells and a warning. Verify the annotation before accepting that result.

`sample-qc.tsv` compares both policies. `retained.tsv` points to the selected raw count matrices and can be passed back as a sparse input manifest. Each retained dataset has `matrix.mtx`, `genes.tsv` and `cells.tsv` in original order. A dataset with no retained cells stays in the QC tables and has no output matrix. Load an exported sample into [variable feature selection](features.md) or [scaling](scale.md) with `--matrix`, `--genes` and `--cells`. These are single-layer metrics before normalization. The command does not merge samples, impose a gene prevalence rule, infer doublets, assign cell types or cluster cells.

**SKIP3** means a required file is missing. Restore it and check paths relative to the manifest. **FAIL2** means the input or settings failed validation. Check record order, dimensions, duplicate IDs, count integrality and the reported thresholds. Failed and skipped batches publish no partial data matrices. Check `analysis-status.json` and use a new output location.

## R053 evidence and limitations

[Ray et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) used Seurat 5.1.0 for 15 human carotid plaque samples. The profile follows the cell filters from body paragraph 19. The authors did not specify spike-in handling or the exact mitochondrial feature list. The [original cohort methods, pages 2–3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11122742.1/res-134-1405-s015.pdf#page=3) describe different RNA filters. Do not carry those criteria into R053. [GSE260657 metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE260nnn/GSE260657/soft/GSE260657_family.soft.gz) label the samples human while listing mouse GRCm38. Confirm the reference with the authors before interpreting genomic coordinates or inferring biological differences.

The [public deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260657) contains 7,690 cells. Applying these thresholds with the literal MT- prefix retains 7,688 including ERCC- rows and 7,606 excluding them. All 82 changes go from pass to fail on exclusion. These are calculated scenarios. The authors’ precise retained set and downstream annotations remain unverified.

[Validation results](qc-results.json) compare each decision and every exported coordinate. The [reference harness](../../../tools/literature/seurat_qc/seurat_reference.R) evaluates the original [Seurat 5.1.0 PercentageFeatureSet](https://github.com/satijalab/seurat/blob/v5.1.0/R/utilities.R#L1139-L1171) and [SeuratObject 5.0.2 count function](https://github.com/satijalab/seurat-object/blob/v5.0.2/R/assay5.R) with simple single-layer accessors. We selected SeuratObject 5.0.2 as a control because the study does not pin that dependency. The harness tests the numerical functions separately from complete Seurat object creation.

For the smallest sample (GSM8121908), a separate [downstream check](../../../tools/literature/seurat_qc/scale_reference.R) starts from the original counts. It compares log-normalization and scaling of ACTB, GAPDH, LIPA, MT-ND1 and CD74 to the existing Java scale command on each QC export. This five-gene panel checks interoperability. It is not the study's variable feature set.

From the repository root, use Python 3.10+, R with Matrix, and a built JAR. Allow about 2 GB of scratch space. The optional download fetches the original public archive and the two source files. Without it, provide the three pinned files in the sources directory. Check the SHA-256 values in [the verifier](../../../tools/literature/seurat_qc/verify_qc.py) before use. Where installation is prohibited, skip this reference comparison until those dependencies are available. The Java QC command can run independently.

```sh
python tools/literature/seurat_qc/verify_qc.py --jar build/cli/omicsmatic-0.4.1.jar \
  --download --sources controls --out qc-check
```
