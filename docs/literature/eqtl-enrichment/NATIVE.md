# Human eQTL enrichment and recall

Use these commands to assess existing human annotation scores against observed eQTLs. The statistical unit changes with the question. Enrichment compares the proportion of unique eQTL loci overlapping an annotation to the corresponding proportion of common background variants. Linking recall counts distinct eVariant–eGene pairs whose interval overlaps an annotation for the same gene. Several eGenes can share one locus. [Published eQTLEnrichment release](https://doi.org/10.5281/zenodo.18320671) · [Study](https://doi.org/10.1038/s41588-026-02695-8)

## Start from author-format tables

```sh
java -jar omicsmatic.jar eqtl-enrichment prepare \
  --eqtls eqtls.tsv.gz --background common.bed --partition partition.bed \
  --tss tss.bed --chrom-sizes genome.sizes --predictions-manifest tracks.tsv \
  --pip 0.5 --distances 10,100,250,1000 --out prepared
```

Supply one genome assembly for every interval input. Intervals are zero-based and half-open, with positive width. The eQTL table requires columns `chr start end varID_hg38 gene_hgnc tissue pip`. Common variants use BED4 with the variant identifier in column four. The partition uses the published class name in column four and accepts the release’s additional BED display columns. TSS BED6 contains the gene symbol in column four. The chromosome-sizes file supplies reference ordering. Within each chromosome, preparation sorts rows by start. Omitting chromosome sizes selects lexical chromosome ordering and can affect the identity of the first common intersection.

The tab-delimited track manifest has columns `biosample`, `path`, `score_column` and `invert`. Use one row per biosample for a single method. A relative path resolves against the manifest's directory. Each track needs `chr`, `start`, `end`, `TargetGene` and the named numeric score column. Use `invert=true` for a lower-is-better score. Score cutoffs supplied to the benchmark then use the signed scale. All tabular inputs can be gzip-compressed using a `.gz` filename.

Preparation uses the inclusive PIP cutoff and retains overlaps with ABC, AllPeaks, Other and OtherIntron intervals. Multiple qualifying partition overlaps repeat the source row. Only genes present in the TSS reference pass the gene filter. Distance is measured between the eVariant start and the mean midpoint of all TSS intervals assigned to that gene. The lower bound is open and the upper bound is inclusive. A zero distance or distance above 30,000 kb retains the source's zero bin. The output files are `variants.bed` (chromosome, start, end, ID, gene, tissue, PIP, bin in kb), `background.bed` (BED4) and `predictions.bed` (chromosome, start, end, biosample, gene, signed score). [Original preprocessing](https://github.com/EngreitzLab/eQTLEnrichment/blob/b04a2a1aaf4c5a2a811347289981e217579d239b/workflow/rules/preprocessing.smk)

## Benchmark a prepared annotation

```sh
java -jar omicsmatic.jar eqtl-enrichment benchmark \
  --variants prepared/variants.bed --background prepared/background.bed \
  --predictions prepared/predictions.bed --map matches.tsv \
  --method scE2G_multiome --threshold 0.177 --steps 10 \
  --distances 10,100,250,1000 --out evaluation
```

The map gives tab-separated `tissue` and `biosample` columns. The command evaluates the tissue-by-biosample comparisons and pools the counts of specified matches into `all_matches` at each score threshold. Use the paper's fixed score, threshold step count, distance bounds and confidence level when comparing studies. The sample command uses the scE2G Multiome cutoff for this paper. `--binary true` uses 0 and 1. `--thresholds FILE` selects explicit cutoffs, one per line. With neither option, Java calculates the quantile and evenly spaced cutoffs from matched correct-gene hits and includes the fixed threshold. `--steps` sets the grid size, so the union can contain more thresholds. [Original threshold selection](https://github.com/EngreitzLab/eQTLEnrichment/blob/b04a2a1aaf4c5a2a811347289981e217579d239b/workflow/scripts/preprocessing/generate_quantile_threshold_span.R)

| Output | Interpretation |
| --- | --- |
| `enrichment.tsv` | eQTL coordinate overlap and common-variant ID overlap at each score cutoff, with confidence intervals and Bonferroni-adjusted strict upper-tail hypergeometric P values. |
| `recall.tsv` | Fraction of eVariant–eGene pairs overlapping an annotation, fraction assigned to the correct gene, and correct-gene fraction among overlapping pairs. |
| `distance-enrichment.tsv` | Distinct eVariant IDs per distance stratum divided by the unique-coordinate denominator. The 0–30,000 kb row counts all overlapping IDs across scores. All distance rows use the unthresholded common overlap count. |
| `distance-recall.tsv` | Pair-level recall at the supplied fixed threshold in each stratum. The 0–30,000 kb row also applies the cutoff. |
| `thresholds.tsv` | Score cutoffs used in the across-threshold analysis. |
| `manifest.yaml` | Input and output SHA-256 values, selected options and run metadata. |

The published common-variant reader takes the first physical overlap of each biosample as its header. Later overlaps with the same ID can still count. An empty common intersection causes an error. The native benchmark measures the gzip size of each prepared eQTL intersection to apply the release's 100-byte gates. Across-threshold counts include intersections of exactly 100 bytes. Automatic threshold generation and distance recall require more than 100 bytes. Preserve original prepared numeric text and ordering for sparse-input comparisons. An empty distance stratum has a missing pair denominator. Undefined statistics are written as `NA`; infinite bounds are written as `Inf`. [Original enrichment code](https://github.com/EngreitzLab/eQTLEnrichment/blob/b04a2a1aaf4c5a2a811347289981e217579d239b/workflow/scripts/enrichment_recall/counts_to_enrichment_across_thresholds.R) · [Original distance recall code](https://github.com/EngreitzLab/eQTLEnrichment/blob/b04a2a1aaf4c5a2a811347289981e217579d239b/workflow/scripts/enrichment_recall/compute_prediction_table_distance.R)

## Recalculate statistics from published counts

```sh
java -jar omicsmatic.jar eqtl-enrichment metrics \
  --counts study-counts.tsv --alpha 0.05 --out metrics
```

The counts table requires `id x1 n1 x2 n2 q_overlap q_link q_total family_size`. Supply a unique row ID, eQTL overlap and total, background overlap and total, overlapping pairs, correct-gene pairs, total eligible pairs, and the full testing-family size. A published subset may omit tests that contributed to the original correction. Preserve missing counts as `NA`. The command returns the original counts and derived statistics in `metrics.tsv`. Its enrichment standard error puts only the eQTL term inside the square root, as in the released R code. It calculates the probability of strictly more than the observed count, then multiplies by the specified family size and caps at one.

**If a run is skipped or fails**, read the terminal diagnostic. Exit 3 identifies a missing input and names the file to restore. Exit 2 identifies malformed input, an incompatible configuration or an occupied output path. Correct the named issue and run again with a new output directory. The original runtime adapter and its dependency recovery steps are documented separately. [Original workflow adapter](ADAPTER.md)
