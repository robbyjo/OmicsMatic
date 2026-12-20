# SPLiT-Pipe count matrices and P085 filtering

For P158, merging sublibraries, ranking candidate barcodes and summarizing wells, use [the Trailmaker commands](trailmaker.md). The following commands cover individual matrices and P085.

**Start after primary processing.** Supply a Parse transcript matrix and both matching CSV files, or supply corrected per-cell measurements for QC. This Java subset does not run the vendor pipeline, align reads, correct barcodes or UMIs, call cells, remove ambient RNA or estimate doublets. Obtain the matching upstream outputs before using these commands. The study does not specify a split-pipe version.

**Check repeated barcodes before accepting a selection.** The source notebook tests membership by barcode across all batches. A barcode that passes in one batch can admit a failed observation in another. Review `qc-differences.tsv` and retain the batch and sublibrary with original observation IDs.

## Run

Use Java 17 or later. Use fresh output directories. The examples use the filenames in [sources.json](splitpipe/sources.json). The QC example needs a separate table from the stage described below.

```sh
java -Xmx5g -jar omicsmatic-0.4.1.jar splitpipe dge --matrix inputs/mini-count_matrix.mtx --genes inputs/mini-all_genes.csv --cells inputs/mini-cell_metadata.csv --out mini
java -Xmx5g -jar omicsmatic-0.4.1.jar splitpipe dge --matrix inputs/mini-count_matrix.mtx --genes inputs/mini-all_genes.csv --cells inputs/mini-cell_metadata.csv --sample Donor_4 --out subset
java -Xmx5g -jar omicsmatic-0.4.1.jar splitpipe qc --input corrected.tsv --out filtered
```

Inspect stderr, `WARNINGS.md`, `summary.tsv` and `analysis-status.json`. An early option or destination error may only reach stderr.

* **SKIP3** exits 3. Restore missing or unreadable inputs or skip that analysis.
* **FAIL2** exits 2. Check the mode, orientation, identifiers, delimiters, dimensions and free space. Retry in a new directory. Never use partial results.
* **NO_RESULT** exits 0 with no selected cells. Confirm the exact sample label or inspect the cutoffs and ties.
* **WARNING** flags checks needed even when a command succeeds. Skip primary processing if you lack access to the original software or data.

## Count tables

Follow the [Parse analysis guide](https://resources.parsebiosciences.com/support-suite/hc/en-us/articles/27066395947412-how-do-i-analyze-my-parse-biosciences-data). Use a cells-by-genes Matrix Market coordinate table of nonnegative integer counts with one CSV metadata row per cell and one gene row per column in physical matrix order. Input can be plain or gzip. Keep separate runs or sublibraries separate if their barcodes collide. Supply UTF-8 CSV with a single header row, one record per line, quoted commas or doubled quotes as needed, and no embedded tabs.

* Genes require unique `gene_id`, plus `gene_name` and `genome`. Repeated symbols stay separate. All fields, including an optional leading index, are preserved in order in headerless `genes.tsv`. The authors' subsequent Scrublet preparation uses columns 2 and 3 for IDs and symbols. The controls have them in columns 1 and 2. Verify the columns before using any downstream loader.
* Cells require one unique barcode field named `cell_barcode`, `bc_index` or `bc_wells`. Optional `species` and `sample` are blank when the columns are absent. Selection requires `sample`. If supplied, integer `tscp_count` or `umi_count` and `gene_count` are checked against the matrix. Investigate discrepancies and file order before proceeding.
* `matrix.mtx` is the gene-by-cell transpose and `barcodes.tsv` gives its column order. `--sample` retains exact matching columns in original order and renumbers them. All other summaries cover the complete input. The converter streams the matrix twice and retains stored zeros. Repeated coordinates are permitted only if all their values are zero. Only positive entries count toward detections.
* `cells.tsv`, `features.tsv` and `samples.tsv` report molecule counts, detections and group summaries. `knee.tsv` reports descending depth by zero-based rank, with ties in input order. The number with at least 1,000 molecules identifies the rank of the first lower count if present. This diagnostic never removes cells.

## P085

See the [paper](https://doi.org/10.1038/s41588-024-01961-x), [pinned code](https://github.com/swaruplabUCI/DSAD_Spatial_Miyoshi_Morabito_2024/tree/5775f130506d80917461fb27226f44130e2ba783/snRNA) and [source and study checks](splitpipe/study.json).

The authors converted unfiltered all-well matrices before CellBender. Their setup preserved all gene columns, wrote the barcode column and transposed counts. They requested 10,000 expected cells and 25,000 droplets for 150 epochs with CUDA. The 1,000-molecule diagnostic does not set those arguments. The authors combined corrected results, filtered below 100 counts and computed Scrublet scores. The two PBMC controls are already cell-filtered and do not supply the study's unfiltered inputs.

For `qc`, supply a tab-separated file with this exact header, distinct observation rows and finite measurements. Use the original batch spelling. Include the entire population at the input to the notebook's percentile step.

```text
cell_barcode	Batch	total_counts	pct_counts_mt	doublet_scores
```

1. Within each batch, require all three metrics strictly below their respective linearly interpolated 95th percentiles. Ties at the cutoff fail.
2. Apply the source's global passing-barcode set. Compare with membership by batch plus barcode. Even the latter can pool sublibraries. Neither membership rule is equivalent to a unique observation ID.
3. Keep 250 through 50,000 counts and at most 10% mitochondrial counts. For `Batch5` also require at least 500 counts and at most 5% mitochondrial counts.

`qc-batches.tsv` records cutoffs and counts. `qc-decisions.tsv` records each input row and both decisions at each stage. `qc-differences.tsv` isolates discrepancies. `qc-kept.tsv` preserves source-selected fields. The notebook reports 522,791 strict passes among 611,999 rows, then 585,794 by global membership, 510,652 after global bounds and 431,534 after Batch5 limits. Later clustering and exclusions are outside this implementation.

## Verification

* The [legacy control](https://www.parsebiosciences.com/datasets/pbmc-profiling-from-a-healthy-donor/) has 67,322 cells and 58,395 features. The nine stored zeros include one repeated terminal coordinate. Raw table medians of 5,279.5 transcripts and 2,293 detected genes differ from the HTML report's 5,339 and 2,308. Keep both results.
* The [WT Mini v3 control](https://www.parsebiosciences.com/datasets/performance-of-evercode-wt-mini-v3-in-human-pbmcs/) has 4,861 cells and 62,710 features, one stored zero and four samples. All 867 Donor_4 columns were checked after selection.
* The [GEO release](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE233208) contains 396,277 observations and 29,889 genes. All 96 sample IDs matched the case table. All RNA totals, feature counts, regions and fixed QC bounds agreed. The object has 249,217 unique barcodes, 352,920 distinct batch/barcode pairs and 396,277 distinct batch/sublibrary/barcode triples. A notebook checkpoint reports 398,146. The difference of 1,869 remains unexplained here. Use the released matrix to check final counts and fixed thresholds only. The original pre-QC population is unavailable. Recomputing percentiles on survivors would change the input distribution.

Place the ten checksum-pinned files in `inputs` under the listed names. Use Python 3.11+, NumPy, Java and several GiB of free scratch space. Run from the repository root. The verifier checks every stored coordinate, marginals, sample summaries, rank curves and sample selection. Its 1,010 generated observations check QC decisions independently of the released biological data.

```sh
python -I -B docs/literature/splitpipe/verify.py --jar omicsmatic-0.4.1.jar --inputs inputs --out comparison.json
```

For a separate study audit use R with Matrix and enough memory for the full sparse object. Verify the input hashes first. The deposited RDS has two gzip layers. Compare the aggregate output to the released-object section of `study.json`.

```sh
gzip -dc inputs/GSE233208_Human_snRNA-Seq_ADDS_integrated.rds.gz | gzip -dc | Rscript --vanilla docs/literature/splitpipe/study.R inputs/GSE233208_AD-DS_Cases.csv.gz study.tsv
```
