# Trailmaker expression exports and the P158 mouse study

**Supply processed Parse counts or barcode metadata.** Original Trailmaker execution is skipped. Java processes exported measurements. Alignment, barcode correction, deduplication and automatic cell calling require upstream processing. For new data obtain the matching export and its loading plan. Review `WARNINGS.md`, `analysis-status.json` and `manifest.yaml` in each new output directory before using the tables.

## Which command to use

Use Java 17 or later. For the large examples allow a 6 GiB heap and several GiB of free temporary storage.

```sh
java -Xmx6g -jar omicsmatic-0.4.1.jar splitpipe ranks --cells cell_metadata.csv.gz --stage unfiltered --out review
java -Xmx6g -jar omicsmatic-0.4.1.jar splitpipe trailmaker --libraries libraries.tsv --stage unfiltered --cutoffs minimum.tsv --out selected
java -Xmx6g -jar omicsmatic-0.4.1.jar splitpipe trailmaker --libraries libraries.tsv --stage filtered --p158 true --out mouse
```

* **ranks** needs only the cell metadata. It cannot check the reported counts against a matrix.
* **trailmaker** checks and combines expression matrices. Omit `--p158 true` for ordinary combinations. For P085 or a single matrix in 10x orientation see [SPLiT-Pipe](splitpipe.md).
* **filtered** preserves the supplied cell population. **unfiltered** applies the [documented ten-transcript minimum](https://support.parsebiosciences.com/hc/en-us/articles/36215329630228-Guided-walkthrough-Pipeline-Outputs). Those barcodes remain candidates. To select cells explicitly use a tab-separated `minimum.tsv` with columns `sample` and `min_transcripts`. Include each and only each input sample once with a minimum of at least 10. All ties at a minimum pass. Inspect ranks by sample before choosing a cutoff. The vendor's sample-specific knee calculation is unavailable here.

Supply a tab-separated library manifest in merge order. Resolve paths relative to that file. For an already merged export use a single row labelled `combined`.

```text
sublibrary	matrix	genes	cells
s1	s1/count_matrix.mtx.gz	s1/all_genes.csv.gz	s1/cell_metadata.csv.gz
s2	s2/count_matrix.mtx.gz	s2/all_genes.csv.gz	s2/cell_metadata.csv.gz
```

* Use matching cell-by-gene Matrix Market integer counts, sorted by row then column with unique coordinates. The positive entries per row and row sum must equal the cell's gene and transcript counts. An explicit zero remains stored and contributes to neither count.
* Match `gene_id`, `gene_name` and `genome` in the same order across libraries. IDs must be unique. The first file supplies extra annotations. Reconcile those separately before merging. Never collapse rows by gene symbol.
* Use identical metadata headers with `bc_wells`, `sample`, `gene_count`, `tscp_count`, `mread_count`, `bc1_well`, `bc2_well` and `bc3_well`. Check supplied sample and well assignments against your loading plan. Java trusts the well labels. Library labels such as `s1` qualify barcodes with `__s1` unless already present. A combined input must already have unique barcodes.

## Read the results

`ranks.tsv` includes every supplied barcode, ranked within sample by descending transcript count. Ties stay in input order. Use `pass` for the selection decision. `samples.tsv` gives retained cell counts, transcript and read totals and median genes, transcripts and reads. `wells.tsv` gives the totals at each observed well for each of the three rounds. These reads are the sum of metadata values. They cannot recover reads discarded upstream.

The combined `all-sample/DGE_filtered` or `all-sample/DGE_unfiltered` directory holds the matrix and its two CSV files in manifest order. Supplied cutoffs produce a filtered export. **NO_RESULT** means to check the input stage and thresholds. An empty selection has no DGE export. An empty downstream P158 subset leaves the preceding DGE intact. **Exit 3** skips missing files. Supply the required files and retry. **Exit 2** flags malformed or mismatched data. Check ordering, IDs, totals and options and retry in a fresh directory.

## What was checked

[P158](https://www.nature.com/articles/s41588-025-02368-y) reports Trailmaker 1.4.1. See the [pipeline version guide](https://support.parsebiosciences.com/hc/en-us/articles/27076682137236-Trailmaker-User-Guide) and [GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9045351). The [authors' commands](https://github.com/allie-burns/2025_Coda_NatureGenetics/blob/3b37a39fe3568878302a5a6efc89c4cff9ac8173/code/2_singleNuclear-RNAseq/1_runAlignments.sh) in [v1.1.1](https://zenodo.org/records/16834060) use SPLiT-Pipe for primary processing and for combining eight sublibraries. The script gives no separate SPLiT-Pipe release. The catalog retains both descriptions.

The [GSE299740 deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299740) supplies a combined, filtered matrix. The check partitions it using the original sublibrary suffixes and recombines the partitions. It cannot establish the contents of the eight files before filtering.

* The comparison checks 82,954 cell rows, 32,292 genes and 119,394,791 ordered entries including a final zero. The metadata report 424,796,345 transcripts and 1,458,326,076 reads. Removing suffixes would leave 72,077 distinct barcodes. There are 41 extra occurrences of gene symbols.
* The verifier compares 384 well and sublibrary assignments with cached values in the deposited XLSX. For comparison only, replace every space in a workbook label with an underscore, including trailing spaces. The script names a separate XLSM. The cached fraction in C77 exceeds one. Do not normalize the counts to it.
* The optional P158 outputs implement the [released preprocessing](https://github.com/allie-burns/2025_Coda_NatureGenetics/blob/3b37a39fe3568878302a5a6efc89c4cff9ac8173/code/2_singleNuclear-RNAseq/2_seurat_processing.R#L33-L75) through the initial subset. The [reader](https://github.com/satijalab/seurat/blob/v5.2.1/R/convenience.R#L470-L487) and [v5 assay order](https://github.com/satijalab/seurat-object/blob/v5.0.2/R/assay5.R#L344-L389) guide the reconstruction. First retain 82,648 cells with at least 100 genes. Then retain 22,999 features detected in at least 20 eligible cells, including seven matching `^mt-`. Recompute counts before applying strict limits of 300–10,000 detected genes, 500–100,000 transcripts and less than 1% mitochondrial transcripts. Both endpoints of each range are excluded.
* See `study_features.tsv`, `study_cells.tsv` and `study_samples.tsv`. Independent R Matrix calculations give 52,341 passing cells across 11 samples. All 113 `test_1k_` cells pass. Removing those 113 from the input would give the 82,841 nuclei in [Figure 1m](https://www.nature.com/articles/s41588-025-02368-y/figures/1). That arithmetic does not justify removing them. The released subset does not reproduce the figure total. SCTransform, integration and figure reproduction remain unverified.

An [independent mouse dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335423) also used [version 1.4.1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9813464). The metadata-only check covers 3,512,000 unfiltered barcodes, 48 samples and 240 round-specific wells. Exactly 6,564 barcodes have ten transcripts. At 5,415 transcripts, 110,725 are above the cutoff and four tie. Neither global choice yields the reported 110,728 nuclei. No automatic cutoff was inferred.

## Repeat the comparison

Use Python 3.11 or later with Rscript and R package Matrix. The downloader checks seven public file sizes and SHA-256 hashes. On unavailable inputs stop and restore matching files before rerunning. The verifier uses temporary storage and checks every ordered triple, barcode rank, well, sample, feature and cell decision. It writes an aggregate JSON report only after all comparisons pass.

```sh
python -B docs/literature/trailmaker/fetch.py --out inputs
python -B docs/literature/trailmaker/verify.py --jar omicsmatic-0.4.1.jar --inputs inputs --out comparison.json
```
