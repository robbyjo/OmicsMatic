# Native single-end END-seq strand coverage

`bamscale endseq` writes separate positive and negative BigWigs from a coordinate-sorted single-end BAM. Both tracks use RPM with the same denominator across the entire filtered library. Select `author` to follow P011's released END-seq processing script or `bamscale` for the two unsmoothed strand tracks of BAMscale 0.0.9 with a custom RPM factor. P011 names BAMscale and RPM without an executable release. Its released script uses BEDTools to generate strand coverage. [P011](https://doi.org/10.1038/s41586-026-11048-8) · [Author workflow](https://github.com/Gang-Zhen/ENDseq/blob/11d67b12d0700c3a367454540d3570cc4bf15bcd/ENDseq_pipeline_pub/Snakefile) · [BAMscale source](https://github.com/ncbi/BAMscale/tree/faf0bf4af6804f2332c7c1fc58a291faa383bfc8)

```sh
java -jar omicsmatic.jar bamscale endseq --bam single-end.hg19.bam --mode author \
  --blacklist hg19.BLACKLISTED.MERGED.bed --region chr8:127433703-129010006 --out author-chr8
java -jar omicsmatic.jar bamscale endseq --bam single-end.hg19.bam --mode bamscale \
  --binsize 20 --region chr8:127433703-129010006 --out bamscale-chr8
```

| Setting | `--mode author` | `--mode bamscale` |
|---|---|---|
| Positive / negative BigWig | Forward / reverse SAM orientation | Reverse / forward SAM orientation |
| Input filters | Mapped, MAPQ ≥3 by default. Keeps duplicate, nonprimary and QC-fail flags. Drops BED6 rows containing the case-sensitive substring `hap`, `random`, `chrUn` or `chrM`, including the read name. | Mapped, MAPQ ≥0 by default. Drops duplicate, secondary, supplementary and QC-fail flags. |
| Blacklist | Specify the assembly-matched BED mask used in the deposited workflow. Any overlap with the reference span removes the whole record. The report warns when the mask is omitted. | Optional prefilter applied before computing coverage and the RPM denominator. |
| Coverage | The outer BED6 span includes deletions and skipped regions. Both strands have nonnegative values. | Adds coverage for CIGAR `M`. `D`, `N`, and `P` advance the source cursor. `I`, `S`, `H`, `=`, and `X` leave it unchanged. A warning identifies reads with `=` or `X`. |
| Storage precision | Per-base depth times the BEDTools float factor, rounded via genomecov’s six-significant-digit bedGraph output before BigWig float encoding. | Mean coverage across each complete bin times the source float factor, rounded to two decimal places. Default 20 bp. |
| Missing versus zero | Uncovered bases have no interval. | BAMscale emits bins in blocks of up to 25. Within a block with a nonzero rounded value the other bins have explicit zeros. Empty blocks, the last whole bin and a trailing partial bin have no values. |

**Inputs and outputs.** Set `--mapq` to change the minimum mapping quality. `--region CHROM[:START-END]` restricts output to a zero-based, half-open interval while all retained records, including those outside the interval, contribute to the denominator. Output BigWig headers retain the input BAM sequence dictionary and lengths. Adjacent equal values may share an interval. Both modes write `positive.bw`, `negative.bw` and `summary.tsv`. The summary records the minimum MAPQ (`minimum_mapq`), the number excluded by that threshold (`mapq`), other mutually exclusive exclusion counts, total retained reads by strand, the full-precision RPM factor and the output interval counts.

**Warnings and recovery.** With zero retained reads, the summary reports `rpm_factor=NA`, both tracks are empty and `WARNINGS.md` identifies the filtering checks. Paired reads, coordinate disorder or an invalid region produce a failure with an actionable message. If a strand exceeds ten million output intervals, split by `--region` with the same full BAM input so all regions use the same denominator. Use `bamscale endseq-original` for the original executable’s log-ratio track and other normalization options. [Upstream command guide](ORIGINAL.md)

**Verification.** The independent comparator runs BEDTools and BAMscale 0.0.9 on designed alignments and a measured public GM12878 single-end control. It compares every float32 base and every missing-value indicator on both strands across complete and cropped tracks, including one-base and 20-bp BAMscale bins. The GM12878 RNA-seq alignments test coverage arithmetic and read handling. The P011 comparison uses its own human END-seq data. [Native qualification](NATIVE-QUALIFICATION.json) · [Study qualification](STUDY-QUALIFICATION.json)
