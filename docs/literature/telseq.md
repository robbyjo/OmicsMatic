# Human WGS telomere length with TelSeq

The [R003 UK Biobank study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387196/)
used TelSeq v0.0.2 with read length 150 and a cutoff of 10 repeats. The
native Java command uses those settings by default. It estimates mean
telomere length in kilobases from one human whole-genome SAM or BAM file.
It does not perform downstream coverage adjustment, qPCR integration,
trait association tests or the UK Biobank cohort analysis.

```sh
java -jar omicsmatic.jar telseq estimate --input human.bam --out tel-run
```

**Check the terminal-record setting before interpreting read totals.**
The [tagged BAM scan](https://github.com/zd1/telseq/blob/48c2ebcf2694a8396d96b3502a5188b9075ddba6/src/Telseq/telseq.cpp#L214-L233)
processes the BamTools alignment object again when the next read fails at
end of file. The original executable repeated the final alignment in the
synthetic comparisons when its group was eligible. The default
`--terminal-record upstream` reproduces that behavior and warns about the
extra count. If you want each physical alignment counted at most once, use
`--terminal-record once`. That mode can change estimates, especially for
small files. The manifest records the setting and physical record count.

## Select read groups and thresholds

- `--grouping separate` is the default. The command reports each header
  read group independently, ordered by ID. Several groups may represent
  one sample. With declared groups, reads missing an RG tag or carrying
  an undeclared group are skipped and counted in the manifest. Without
  groups, all reads belong to one `UNKNOWN` sample. Confirm single-sample
  provenance before using such a file.
- `--grouping merge` follows the upstream `-m` calculation for a single
  individual. It uses the integer mean of group totals and integer-truncated,
  group-size-weighted averages of mapped, duplicate and histogram counts.
  The length is recomputed from the resulting bins. For pooled single-sample
  counts, `--grouping ignore` corresponds to `-u` and ignores read tags.
  Both aggregation options fail when the header declares multiple samples.
- `--read-length 150 --threshold 10` corresponds to `-r 150 -k 10`. The
  length determines the histogram capacity. The cutoff must be positive
  and no larger than the length divided by six, rounded down. For the
  original program's 100-base defaults, supply `--read-length 100 --threshold 7`.

Only human WGS measurement is supported. Supply an intact alignment file.
This command does not use a reference genome or index. It does not handle
CRAM, exome-interval exclusions, arbitrary motifs or multi-file aggregation.

## Read and interpret the tables

`estimates.tsv` contains the upstream column names, including read group,
library, sample, total, mapped and duplicate counts, `LENGTH_ESTIMATE`,
repeat counts `TEL0` through `TEL25` at the study settings, and ten GC bins.
The calculation follows the [original constants](https://github.com/zd1/telseq/blob/48c2ebcf2694a8396d96b3502a5188b9075ddba6/src/Telseq/telseq.h)
and [length and repeat functions](https://github.com/zd1/telseq/blob/48c2ebcf2694a8396d96b3502a5188b9075ddba6/src/Telseq/telseq.cpp#L468-L527).

1. Count nonoverlapping occurrences of the human telomere motif and its
   reverse complement separately. Keep the larger count. Mapping quality,
   unmapped, duplicate, secondary, supplementary and QC-failure flags do
   not exclude an alignment. Reads exceeding the configured repeat capacity
   still contribute to totals but are excluded from both histograms.
2. Compute GC fraction over the actual sequence length, including ambiguous
   bases in the denominator. The upstream binning uses double-precision
   fractions against single-precision constants. GC4 and GC5 constitute the
   normalization count. A simple inclusive comparison with 48% and 52% can
   disagree at the boundaries.
3. Divide the count at or above the repeat threshold by the normalization
   count, multiply by 332,720,800, then divide by 1,000 and 46. The Java
   implementation follows the original single-precision arithmetic and
   six-significant-digit display.

**Never substitute zero for `UNKNOWN`.** The companion `diagnostics.tsv`
reports the numerator, denominator and reason for each group. No normalizing
reads, no qualifying repeats, and an estimate over 1,000,000 kb all produce
`UNKNOWN`. An empty ungrouped file in upstream mode reproduces the original
single empty observation and still has no length estimate. Even a completed
run may have no usable estimates. Check `WARNINGS.md`, `analysis-status.json`
and `manifest.yaml` for details.

**SKIP3** means the input was unavailable. Restore it and retry with a fresh
output directory. **FAIL2** covers invalid thresholds, unsupported grouping,
mixed-sample aggregation, read errors or unsupported input. Check the
alignment and settings before retrying. Neither status publishes partial
measurement tables.

## Reproduce the reference comparison

**Upstream version caveat.** The [v0.0.2 tag](https://github.com/zd1/telseq/tree/v0.0.2)
points to `48c2ebcf2694a8396d96b3502a5188b9075ddba6`. Its [configuration](https://github.com/zd1/telseq/blob/48c2ebcf2694a8396d96b3502a5188b9075ddba6/src/config.h)
still advertises `0.0.1`. The reference harness checks the tagged files by
SHA-256 and separately verifies the embedded banner.

On Linux with g++, BamTools development files, samtools and Python 3,
collect the following unmodified files from [the pinned tree](https://github.com/zd1/telseq/tree/48c2ebcf2694a8396d96b3502a5188b9075ddba6/src)
in one flat private directory. Use `config.h`, `Telseq/telseq.cpp`,
`Telseq/telseq.h`, `Util/Util.cpp`, `Util/Util.h`, `Util/Timer.h` and
`Util/prettyprint.h`. The [builder](telseq/reference.py) compiles the original,
generates synthetic human BAM files and records the inputs and output tables.
The original comparison used g++ 13.3, BamTools 2.5.2 and samtools 1.19.2.

```sh
python3 docs/literature/telseq/reference.py --source /private/tagged-files \
  --work new-original --receipt /private/telseq-reference.json
python3 docs/literature/telseq/verify.py --source /private --java /path/to/java \
  --jar omicsmatic.jar --work new-check --receipt new-check.json
```

The [verifier](telseq/verify.py) uses the Python standard library and pins
the digest of all original tables. It compares every field on nine cases
in BAM and equivalent SAM form. The 13 output rows per format comprise
seven estimates and six `UNKNOWN` results. The comparison includes mixed
orientations, GC boundaries, above-capacity repeats, malformed group
assignments, duplicate and unmapped reads, empty inputs, aggregation and
out-of-range estimates. Separate checks cover the single-pass option,
missing files, invalid cutoff and the multi-sample pooling guard. These
fixtures do not establish cohort-scale performance or agreement with
the restricted UK Biobank data.
