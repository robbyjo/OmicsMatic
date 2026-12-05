# SnapATAC2 single-nucleus chromatin accessibility

OmicsMatic can convert paired alignments to fragments, compute per-cell quality metrics, score doublets, count gene activity and cluster cells. `qc-native` computes the fragment QC in Java and can write a sparse cell-by-tile matrix. The other commands use original SnapATAC2. The EasySci study reports 1.99.99.3. For the adult mouse brain atlas we selected 2.4.0, the latest release within the version range the authors documented. The exact atlas patch is unknown. [EasySci methods](https://doi.org/10.1038/s41588-023-01572-y) · [Atlas software record](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/README.org)

## Count fragments and assess cells

```sh
java -jar omicsmatic.jar snapatac2 fragments --bam alignments.bam --barcode-tag CB --out fragment-run

java -jar omicsmatic.jar snapatac2 qc --version 2.4.0 \
  --fragments fragment-run/results/fragments.tsv.gz --chrom-sizes mm10.sizes \
  --annotation transcripts.gff3.gz --out qc-run

java -jar omicsmatic.jar snapatac2 qc-native --version 1.99.99.3 \
  --fragments fragments.tsv.gz --chrom-sizes mm10.sizes \
  --annotation transcripts.gff3.gz --min-fragments 1500 --min-tsse 2 \
  --bin-size 500 --out native-qc
```

The atlas stored barcodes at the start of read names. Without a tag or a user-provided expression, `fragments` applies the authors’ regular expression `^(\w+):.+`. For a tagged BAM, specify the appropriate two-character tag, such as `CB`. The upstream function receives paired reads, shifts of +4 and −5 bases and `min_mapq=30` from the published code. The output records original alignment statistics and deduplicated fragments with multiplicity. [Author BAM processing](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/01.clustering/script/sa2.qc.dlt.py)

For either QC engine supply tab-separated chromosome, zero-based start, exclusive end, barcode and multiplicity. Both QC releases accept transcript records in GFF3 or GTF. Minimal annotations with the same 1,975 transcript intervals produced identical TSSe values for all 180 test barcodes. [Annotation comparison](ORIGINAL-ANNOTATION.json) Use the same reference and chromosome names for the fragments, chromosome sizes and transcript annotation. The QC commands consume already shifted coordinates. Each barcode gets its fragment count, transcription start site enrichment (TSSe), duplication fraction, mitochondrial fraction and keep decision in `results/qc.tsv`. The original command also writes a version-specific `qc.h5ad` containing the retained observations.

The atlas preset requires at least 1,000 fragments and TSSe of at least 10. The EasySci preset uses 1,500 and 2. Both defaults require the cell to pass both thresholds. The EasySci article gives both cutoffs without providing its Boolean expression. To explore retaining cells that pass either threshold, set `--qc-rule either-pass`. Supply `--min-fragments` and `--min-tsse` to change thresholds. The software records the chosen rule. Use the same annotation in both engines when comparing TSSe. The atlas methods specify GENCODE M16 for TSSe, while the 2.4.0 packaged mm10 genome points to M25 BASIC. [Atlas methods](https://doi.org/10.1038/s41586-023-06824-9)

The native guide gives the exact per-release multiplicity, coordinate and sparse tile conventions. [Native QC and output axes](NATIVE.md)

## Score doublets

```sh
java -jar omicsmatic.jar snapatac2 doublets --input qc-run/results/qc.h5ad \
  --blacklist mm10-blacklist.bed --threshold-mode probability --threshold 0.5 --out doublet-run
```

Run this command separately for each sample. Original 2.4.0 creates 500-bp tiles, applies blacklist and coverage filtering with 0.005 lower and upper quantiles, and runs the modified Scrublet procedure with an expected doublet rate of 0.08. `doublets.tsv` reports the raw score, model probability and threshold call for each barcode. The paper describes a score threshold. The authors’ final removal script retains cells with probability ≤0.5, so the command defaults to calling a doublet when **probability >0.5**. Choose `--threshold-mode score` to apply the threshold to the raw score. `doublets.h5ad` retains all input cells and their scores. A cell with an undefined threshold value has no singlet assignment. Check its warning and scores. Use `results/singlets.tsv` directly with `--barcodes` in later steps. A deposited file whose doublets were already removed can support rescoring of survivors only. [Authors’ removal script](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/01.clustering/script/sa2.rm.dlt.py)

## Count gene activity and cluster cells

```sh
java -jar omicsmatic.jar snapatac2 gene-activity --input qc-run/results/qc.h5ad \
  --annotation gencode.vM25.basic.annotation.gff3.gz --barcodes doublet-run/results/singlets.tsv --out gene-run

java -jar omicsmatic.jar snapatac2 cluster --input qc-run/results/qc.h5ad \
  --blacklist mm10-blacklist.bed --barcodes doublet-run/results/singlets.tsv --level 1 \
  --resolutions 0.2,0.8,1.0 --out cluster-run
```

Use an H5AD containing the 2.4.0 insertion representation. `singlets.tsv` is a one-column TSV headed `barcode`. The optional subset keeps source cell order. Gene activity uses the original `make_gene_matrix` on insertions with gene identifiers and writes `activity.h5ad`. For clustering, each run processes one group of cells. Reuse selected parent-cluster barcodes for the next level. The atlas applied its fourth level to parents with at least 400 cells. [Atlas clustering methods](https://doi.org/10.1038/s41586-023-06824-9)

Clustering builds 500-bp tiles, selects features after coverage and blacklist filtering, and uses the original weighted cosine spectral embedding without subsampling. The mouse default uses chromosomes 1–19, X and Y with the `chr` prefix. Set `--chromosomes` for a different reference. Levels 1 and 2 request 50 components, levels 3 and 4 request 30. If the upstream embedding has lower rank, the warning reports the actual dimensions used. The default graph has 50 exact nearest neighbors. The study’s deposited configuration specifies `exact` and weighted modularity Leiden with minimum cluster size 50. [Author clustering configuration](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/01.clustering/config.yaml)

By default the command evaluates resolutions 0.1 through 2.0 in increments of 0.1. `clusters.tsv` gives each barcode’s label at each resolution. `resolutions.tsv` gives cluster counts, unassigned cells and a silhouette diagnostic on up to 20,000 fixed-seed cells, excluding unassigned cells. Select the resolution appropriate to the group. A silhouette needs at least two represented clusters. The H5AD retains the tiles, selected-feature mask, embedding, graph and labels. Large full-cohort embeddings require substantial memory. The authors report around 300 GB for their 2.3-million-cell atlas. [Atlas methods](https://doi.org/10.1038/s41586-023-06824-9)

## Runtime and warnings

For upstream commands on Linux x86-64, install each required release in its own private prefix using CPython 3.10. The installer verifies the original wheel. Java discovers the documented prefix, or accepts `--python /absolute/path/to/bin/python`. Version-specific environment variables are `SNAPATAC2_PYTHON_2_4_0` and `SNAPATAC2_PYTHON_1_99_99_3`.

```sh
bash tools/literature/snapatac2/install_cpu.sh 2.4.0 \
  "$HOME/.local/opt/omicsmatic/snapatac2/2.4.0" /path/to/python3.10 /path/to/downloads
```

**SKIP3** identifies an unavailable input or original runtime. Restore the named input or install the indicated edition where permitted. **FAIL2** identifies invalid data, an upstream failure or an unreportable calculation. Inspect `WARNINGS.md`, `original.log` when present, and `results/run.json`, then choose a new output directory for the retry. A run where no cells pass preserves the QC table and warns before returning exit 2.

The release comparisons use public PBMC data and compare the contents of the count matrix, selected features, neighbors, clustering labels and BAM-derived fragments. The study report describes which deposited inputs can reproduce each analysis. [Original QC and doublet controls](ORIGINAL-CONTROLS.md) · [BAM, gene activity and clustering comparisons](PIPELINE-COMPARISON.json) · [Processed atlas data](STUDIES.md) · [Raw mouse-brain reads](STUDIES-RAW.md)
