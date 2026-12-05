# Calibration against original mosdepth

This software check uses the three exact original Linux releases. It compares ordered per-base run-length intervals, region means and medians, and threshold-base counts through the normal packaged Java command. Each comparison checks the requested files’ presence and their complete decompressed TSV bytes, including original row order, labels, numerical precision and threshold headers. CSI index encoding and upstream summary/distribution files are outside this comparison. [Machine-readable comparisons](ORIGINAL-COMPARISON.json) · [Source releases and installation](RUNTIME.md)

## Controls

All 33 original-versus-packaged runs matched. The 70 compared tables contained 921 per-base lines, 168 region lines and 141 threshold lines, including threshold headers. All 1,230 lines agreed byte for byte. These controls completed without warnings.

| Alignment or option profile | What the check measures |
| --- | --- |
| Released human chromosome 1 mate pair | The authors’ expected RLE has one 80-base segment at depth one, flanked by two zero-depth segments. |
| Released human mitochondrial mate pair | Ordinary mode reports one 80-base footprint. Fast mode reports depth two over the overlap and reproduces the four original intervals. |
| Released human chr22 example | Ten alignments include coincident mate starts, overlapping and separated pairs, and single alignments. Ordinary mode exercises the supported alignment-based calculation. |
| Constructed generic alignment | Split CIGARs, reads with deletions and skipped reference bases, insertions, soft and hard clipping, supplementary and secondary records, duplicates, quality failures, any-bit inclusion, MAPQ, overlapping mates, exact contig ends, zero-width regions and untouched contigs. |
| Constructed 65,536-read alignment | The source median is 65,535 while the per-base depth is 65,536. A one-base interval meets thresholds 65,535 and 65,536 and misses 65,537. |
| P036 options | Version 0.3.5 computes the three original public VarDict fixture-region means and per-base output from the public human Colo829 BAM. |
| P214 options | Version 0.3.11 computes 34 windows, including the final short window, on the released human MT alignments using the authors’ 500-base median and suppressed per-base output. |
| P216 options | Version 0.3.3 reads a generic indexed CRAM with its matching explicit FASTA and emits medians for eight named intervals. The original run uses four decompression threads. |

The first three fixtures and golden expectations come directly from the mosdepth authors. The Colo829 BAM and BAI use the existing archived public VarDict generations. The remaining alignment fixtures are constructed for software testing. Applying a paper’s option profile here does not establish participant or paper-level results. [Original release tests](https://github.com/brentp/mosdepth/blob/e065a5f38ad6ff6c612a63d32f82fcfb6c00915d/functional-tests.sh) · [Public reference provenance](REFERENCE-GCS.json)

## Differences that affect interpretation

**Untouched contigs depend on the selected edition.** A contig that has no alignment records is absent from per-base RLE in releases 0.3.3 and 0.3.5. Release 0.3.11 emits a full-length interval at depth zero. If alignments exist but all fail the filters, all three releases emit the full zero-depth interval. For a five-base interval on the latter contig, the zero-depth threshold counts five bases. The same threshold counts zero on a completely untouched contig. All three emit 0.00 for a zero-width region and a zero count for every threshold. [0.3.3 source](https://github.com/brentp/mosdepth/blob/be00d6fb24b0db0c653aa492b7702b7540f587ce/mosdepth.nim) · [0.3.11 source](https://github.com/brentp/mosdepth/blob/e065a5f38ad6ff6c612a63d32f82fcfb6c00915d/mosdepth.nim)

The median uses the lower middle depth for an even number of bases. In a control with four depth-one bases and four zero-depth bases the mean is 0.50 and the median is 0.00. All three versions use a 65,536-bin histogram for median calculation. Ordinary coverage excludes SAM flags masked by 1796 by default; supplementary alignments pass that default filter. The CIGAR-aware mode discounts overlapping proper mates and skips reference gaps. Fast mode uses the alignment spans, which changes depth when mates overlap or a CIGAR contains a reference gap. [Original coverage implementation](https://github.com/brentp/mosdepth/blob/e065a5f38ad6ff6c612a63d32f82fcfb6c00915d/mosdepth.nim) · [Original median implementation](https://github.com/brentp/mosdepth/blob/e065a5f38ad6ff6c612a63d32f82fcfb6c00915d/depthstat.nim)

## Replay

From the OmicsMatic repository, restore the public sources into a directory named `sources` or run the first command. The helper first tries the existing VarDict GCS generations for the human cell-line files, then uses the immutable public upstream source if GCS access is unavailable. It checks the same sizes and hashes on either path. The original stage creates a new work directory; the packaged stage compares a new JAR once. The report records any unequal rows, and the checker exits unsuccessfully if equality fails. [Exact GCS restore commands](REFERENCE-GCS.json)

```sh
python3 -B tools/literature/mosdepth/references.py sources
for v in 0.3.3 0.3.5 0.3.11; do
  python3 -B tools/literature/mosdepth/setup_runtime.py --version "$v" --install --file "sources/$v-mosdepth"
done
python3 -B tools/literature/mosdepth/qualify.py original sources matched
python3 -B tools/literature/mosdepth/qualify.py packaged sources matched \
  --jar "$JAR" --report ORIGINAL-COMPARISON.json
```
