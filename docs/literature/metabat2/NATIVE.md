# Native MetaBAT2 2.12.1 depth calculations

## Per-contig read depth

```sh
java -jar build/cli/omicsmatic-0.4.1.jar metabat2 depth --bams bam-files.txt --out result-depth
```

Place one BAM path per line. Relative paths resolve against the list file. BAMs must use the same ordered contig dictionary. Each record is read once for the coverage calculation. The mean and variance use the current contig's positional counts. Per-sample summaries are retained until all BAMs have been processed, preserving input column order. The implementation also checks file digests before publishing. The output is `depth.tsv`.

| Option | Default | Effect |
| --- | --- | --- |
| `--percent-identity` | 97 | Minimum alignment identity as a whole-number percentage |
| `--min-mapq` | 0 | Minimum alignment mapping quality |
| `--min-contig` | 1 | Minimum length in bases for the output table |
| `--include-edge-bases` | false | Include both contig ends in depth calculations |
| `--max-edge-bases` | 75 | Maximum bases trimmed from each end |
| `--no-variance` | false | Use the release's per-read overlap calculation and omit the variance columns |
| `--assembly` | optional | Check the FASTA dictionary and apply the release's reference-assisted mismatch rule |

The original excludes secondary, duplicate, QC-fail and unmapped reads, and includes supplementary alignments that pass the other conditions. Identity divides the exact matches by aligned match/mismatch positions plus inserted and deleted bases. Soft clips are outside the denominator. The original stores the cutoff in single precision. Exactly 97 matches in a gap-free 100-base read can therefore fall below the default threshold.

JGI updates its estimate of average read length as the library is read. Its choice of edge length when closing a contig and its final denominator when pooling BAMs can differ. Its variance mode counts aligned positions including substitutions. Its no-variance mode removes NM substitutions from the within-edge overlap per read. The two modes can legitimately produce different mean depth. When NM is absent, the run preserves the original estimate and warns. For alignments using both M and X, the historical identity estimate can depend on their order. When a reference is supplied, this release consults reference bases for M operations on the first target. [Historical JGI source](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/src/jgi_summarize_bam_contig_depths.cpp)

The table preserves the original six-significant-digit formatting and single-precision accumulators. A finalized one-base contig has undefined sample variance and retains the original `-nan` value. Some unobserved contigs receive initialized zero fields. Keep the warning alongside these values. The total column uses the historical cumulative integer conversion and per-library corrected lengths.

## Per-bin depth

```sh
java -jar build/cli/omicsmatic-0.4.1.jar metabat2 bin-depths --depth result-depth/depth.tsv --bins bin-fastas.txt --out result-bin-depths
```

Supply one bin FASTA path per line in the desired output order. The first word of each FASTA header is its contig ID. The output, `bin-depths.tsv`, uses the filename exactly as listed. It weights each contig's reported total depth by the length in the depth table. Its SD is the length-weighted population SD of the contig means. It prints both depth measures to two decimal places. Duplicate FASTA headers contribute repeatedly, as in the original Perl utility. A contig missing from the table contributes zero length and depth and produces a warning. An empty bin has length zero and both summaries are zero. [Original aggregateBinDepths.pl](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/aggregateBinDepths.pl)

The original executable handles genome binning. Choose `bin-original` to produce new bin memberships. [Adapter guide](ADAPTER.md) · [Native verification](NATIVE-COMPARISON.json)
