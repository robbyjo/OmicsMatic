# Sequencing depth with mosdepth

Use `mosdepth coverage` to produce per-base coverage runs, interval or fixed-window means and medians, and the number of bases at specified depth thresholds. It reads an indexed, coordinate-sorted BAM or CRAM and writes BGZF BED files with CSI indexes. The coverage calculation runs in Java. [Original software](https://github.com/brentp/mosdepth) · [Study commands and evidence](STUDIES.md)

## Running the three study profiles

Choose an unused output directory. The following examples use an OmicsMatic executable JAR and files on your own machine.

```sh
# P036 target coverage and per-base track
java -jar "$JAR" mosdepth coverage --version 0.3.5 \
  --bam normal-tissue.bam --bed targets.bed --out normal-tissue-coverage

# P214 lower-median depth in nonoverlapping 500-base windows
java -jar "$JAR" mosdepth coverage --version 0.3.11 \
  --bam haplotagged.bam --window 500 --stat median \
  --per-base false --out window-coverage

# P216 median exon coverage, using the reference matching the CRAM
java -jar "$JAR" mosdepth coverage --version 0.3.3 \
  --bam sample.cram --reference GRCh38.fa --bed matched-exons.bed \
  --stat median --per-base false --out exon-coverage
```

Supply the alignment index next to the BAM or CRAM. CRAM also requires a matching FASTA and its `.fai`. BED coordinates have zero-based starts and exclusive ends. An optional fourth column supplies the region label. To count bases at or above a series of depths, pass `--thresholds 1,10,20` with `--bed` or `--window`.

## Reading the output

- `results/per-base.bed.gz` records runs of adjacent bases with the same depth, including uncovered stretches.
- `results/regions.bed.gz` gives mean or lower-median depth. For an even number of bases, the source median uses the lower of the two middle values. Its histogram caps the reported median at 65,535. Per-base depth and threshold counts retain higher values.
- `results/thresholds.bed.gz` reports the number of bases that reach each requested threshold.
- Each BED has an adjacent `.csi` for coordinate lookups, for example `tabix exon-coverage/results/regions.bed.gz chrY:10000001-11000000`. The index supports coordinates up to 536,870,912 bases. `results/run.json` records the selected version, filters and counted rows.

The default excludes unmapped, secondary, QC-failed and duplicate reads (SAM flag mask 1796). The default algorithm follows reference-consuming CIGAR operations and corrects proper-pair overlap. Fast mode instead covers the alignment span, including gaps, and counts both overlapping mates. With the original 0.3.3 and 0.3.5 static executables, chromosomes that have no alignment records are omitted from the per-base track. Version 0.3.11 emits a chromosome-length zero-depth run for them. A chromosome with only filtered records is a separate case.

## Warnings and recovery

- **SKIP3** means that an input or supported execution mode is unavailable. Restore the matching alignment, index and reference, or use the pinned original for fragment mode, quantization, D4 and other upstream-only operations. Installation and checksum instructions are in the [runtime guide](RUNTIME.md).
- **FAIL2** means the command rejected an input or could not complete the requested operation. Read the console message and any `WARNINGS.md`. Check the input sort order, chromosome names, coordinate bounds and reference identity, then retry in a new directory.
- **Historical index discrepancy.** On the constructed controls, all three upstream releases produced threshold indexes for which the system tabix reader sometimes tried to parse the header as data. Two boundary queries against their fixed-window indexes returned an extra row. The native indexes use BED's half-open bounds. Native queries were checked against direct scans of the original decompressed files. [Index and coverage comparison](RANDOM-COMPARISON.json)
- **Study reproduction.** P036’s cross-sample off-target selection and P216’s matched-exon normalization are subsequent analyses. The P216 public benchmark uses a reference sample. A complete patient replay needs the original study alignments and preprocessing. [Study input availability](STUDIES.md)

[Original-release comparisons](ORIGINAL-COMPARISON.json) · [Matched-exon and window comparisons](P216-PANEL-COMPARISON.json) · [Build and command-line checks](BUILD.json)
