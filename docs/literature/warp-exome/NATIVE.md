# Native WARP exome operations

The Broad single-sample germline exome releases 3.0.0 and 3.0.4 share the three operations below. Each command takes a new output directory. The run manifest records the input checksums, the result counts and any warnings. Use `warp-exome run-original` with the desired release to execute the original task or larger workflow. [WARP 3.0.0](https://github.com/broadinstitute/warp/tree/02febb52a10c859918760a38b15fac6f7ef3eeea/pipelines/broad/dna_seq/germline/single_sample/exome) · [WARP 3.0.4](https://github.com/broadinstitute/warp/tree/6d22b41e75a0486f5d15a183d40e5ba1053de33e/pipelines/broad/dna_seq/germline/single_sample/exome)

## Restrict the VerifyBamID reference to the capture targets

```sh
java -jar omicsmatic.jar warp-exome contamination-resources \
  --targets capture.interval_list --bait-set exome \
  --sites-bed 1000g.phase3.100k.b38.vcf.gz.dat.bed \
  --sites-ud 1000g.phase3.100k.b38.vcf.gz.dat.UD \
  --sites-mu 1000g.phase3.100k.b38.vcf.gz.dat.mu --out exome-sites
```

Use the three matching, headerless files from one VerifyBamID reference and a target list on the same assembly with matching sequence names. The target list has 1-based inclusive coordinates. The five-column sites BED has a chromosome, 0-based start, exclusive end and two allele columns. UD loadings and mu values correspond to BED rows **by position**. Use the original reference order in all three files. [Broad public GRCh38 contamination resources](https://console.cloud.google.com/storage/browser/gcp-public-data--broad-references/hg38/v0/contamination-resources/1000g)

For each source site, `target_overlap_counts.txt` gives the number of overlapping targets, counting repeated and overlapping targets separately. Every site with a positive count contributes one row to each of the three files prefixed with the bait-set name, preserving input order and field text. The original WDL uses the awk assignment that converts the target start as its print condition. Consequently it omits **the entire target** when its original start is 1. The native manifest counts these omissions and emits a warning. A zero-site result or differently sized input resources produces a visible failure. Check the genome build, sequence names, target coverage and reference edition. [Broad resource task, 3.0.0](https://github.com/broadinstitute/warp/blob/02febb52a10c859918760a38b15fac6f7ef3eeea/tasks/broad/BamProcessing.wdl) · [3.0.4](https://github.com/broadinstitute/warp/blob/6d22b41e75a0486f5d15a183d40e5ba1053de33e/tasks/broad/BamProcessing.wdl)

## Calculate WARP contamination from a VerifyBamID fit

```sh
java -jar omicsmatic.jar warp-exome contamination \
  --self-sm sample.selfSM --out sample-contamination
```

Supply the tab-delimited `.selfSM` from the upstream VerifyBamID fit for one sample. WARP reads the named columns `FREELK0`, `FREELK1` and `FREEMIX`. Both likelihoods zero is a failed fit. For a usable row the result is `FREEMIX / 0.75`. The task preserves values above one. `contamination.txt` contains the scalar for downstream use. `contamination.tsv` also retains the likelihoods, raw mixture estimate and divisor. An explicit nonzero `--factor` changes the divisor and produces a warning if it differs from the release setting. An empty or multi-sample table cannot supply the single scalar required by the WDL. For alignment-based estimation, run the original `check-contamination` task with the BAM, reference and matched resources. [Fit and calculation](https://github.com/broadinstitute/warp/blob/02febb52a10c859918760a38b15fac6f7ef3eeea/tasks/broad/BamProcessing.wdl) · [WARP factor](https://github.com/broadinstitute/warp/blob/02febb52a10c859918760a38b15fac6f7ef3eeea/tasks/broad/UnmappedBamToAlignedBam.wdl)

## Scatter calling intervals

```sh
java -jar omicsmatic.jar warp-exome scatter \
  --intervals exome_calling_regions.v1.interval_list \
  --scatter-count 50 --break-bands 0 --out exome-scatter
```

Supply a Picard interval list with its sequence dictionary. WARP sorts in dictionary order, merges overlapping and adjacent intervals, and optionally breaks the resulting intervals at multiples of the supplied band width. Width 0 disables band splitting. The original Picard 2.23.8 balancing mode keeps these pieces whole. It can pass its ideal shard size when the remaining shards would otherwise have a greater average size. The requested count is an upper bound. A header-only list emits zero shards. A count of one fails in the original WDL because its output operand is a precreated directory when Picard expects a file. Supply a count of at least two. [WARP scatter task](https://github.com/broadinstitute/warp/blob/02febb52a10c859918760a38b15fac6f7ef3eeea/tasks/broad/Utilities.wdl) · [Picard balancing implementation](https://github.com/broadinstitute/picard/blob/2.23.8/src/main/java/picard/util/IntervalList/IntervalListScattererWithoutSubdivisionWithOverflow.java)

`scatter.tsv` lists each emitted shard, its relative path, its interval count and covered bases. The interval lists follow the WDL's names, for example `out/temp_0001_of_50/1scattered.interval_list`. Each list preserves the source dictionary and carries a program header identifying the native run. Running Picard from Broad’s pinned image independently reproduced six expected interval rows across 17-, 12- and 7-base shards in a control spanning two chromosomes, overlapping names, mixed strands and a band boundary. The same release emitted one shard for a single indivisible interval with six requested, emitted none for an empty input, and rejected a count of one. [Original WDL output naming](https://github.com/broadinstitute/warp/blob/6d22b41e75a0486f5d15a183d40e5ba1053de33e/tasks/broad/Utilities.wdl)
