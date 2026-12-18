# CoverM 0.6.1 genome mean

The [P054 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) reports CoverM 0.6.1 with `-m mean` for the coverage of dereplicated genomes. The Java command accepts prepared coordinate-sorted BAM files. It performs the mean calculation locally and requires no CoverM installation.

## Calculate mean coverage

For one file with several genomes, make a tab-separated file `groups.tsv` without a header. Each row gives a genome name followed by a contig name exactly as it appears in the BAM sequence dictionary. The first whitespace-delimited word of the contig field is used. Keep contig assignments unique.

```tsv
Bin1	contigA
Bin1	contigB
Bin2	contigC
```

```sh
java -jar omicsmatic-0.4.1.jar coverm genome -m mean --bam sample.bam --genome-definition groups.tsv --out means
```

For several samples, replace `--bam sample.bam` with `--samples samples.tsv`. Use this header and one unique sample name per row. Relative BAM paths resolve from the directory containing the table. For a single BAM use `--sample NAME` to override the filename stem.

```tsv
sample	bam
S1	first.bam
S2	second.bam
```

Choose one grouping method.

* `--genome-definition groups.tsv` keeps genome order from the file. Unassigned references are excluded. Missing declared contigs contribute no length. Both conditions produce warnings. A complete mismatch fails.
* `--separator =` groups consecutive BAM dictionary entries by the prefix before the first equals sign. Use another single printable ASCII character if needed. Every reference needs a prefix and separator. Disjoint groups with the same prefix require an explicit definition.
* `--single-genome` pools all references under `genome1`.

Use consistent reference names and lengths across samples. The command checks the set of output genome names and computes each denominator from that sample's dictionary. Review the denominator per sample when comparing means.

## Read the results

* `coverage.tsv` has a row per genome, with one **Mean** column per sample. The values are depth in reads per position.
* `metrics.tsv` separates reference counts, observed reference counts, admitted reads, eligible positions, distinct covered positions, summed depth, covered fraction, mean and status. A zero may indicate no reads, absent references, no eligible positions or insufficient breadth. Review status before interpreting it as absence.
* `WARNINGS.md`, `analysis-status.json` and `manifest.yaml` give diagnostics, settings and input/output hashes. Successful runs publish a new directory together. No BAM index is required.

**WARNING · SKIP3** indicates inaccessible inputs or paths. Restore the missing BAM, sample sheet or group file and check permissions. **ERROR · FAIL2** indicates an invalid input, option, grouping or failed publication. Verify coordinate sorting in both header and records, reference lengths, alignment bounds, integer NM tags and the BGZF end block. Resolve any conflicts and choose a fresh output directory. Failures report to standard error and leave no newly published scientific table.

## Which bases count

The defaults follow [CoverM 0.6.1](https://github.com/wwood/CoverM/tree/0056336d4b245064a23e5b40197b29607fb1fe56). The method is fixed to `mean`. Input is a complete coordinate-sorted BAM with an `@SQ` dictionary. The strict Java reader rejects missing sort declarations, decreasing coordinates and invalid mate coordinates.

1. Count mapped primary alignments including duplicates and QC-failed reads. With `--proper-pairs-only`, require the proper-pair flag. Count overlapping mates separately. Aligned blocks M, = and X contribute depth. Deletions and reference skips move the cursor without adding depth. NM is required on admitted records. Mismatches are included.
2. `--contig-end-exclusion 75` excludes the first and last 75 bases per observed reference. With end exclusion E and length L, use zero-based positions in [E, L−E). Observed references with L ≤ 2E contribute nothing. The [release estimator](https://github.com/wwood/CoverM/blob/v0.6.1/src/mosdepth_genome_coverage_estimators.rs#L206-L222) counts **unobserved** references shorter than 2E at full length and all other unobserved references at L−2E.
3. Pool counts and lengths across the genome. Count each distinct covered base once for the fraction. Divide total depth by eligible length for the mean. Both ratios use 32-bit floating-point division. The result is zero with no eligible bases or if the fraction is strictly below the threshold.
4. `--min-covered-fraction 10` means 10%. Values below 1 are proportions, so `0.1` also means 10%. The value `1` means **1%**. Set `0` to disable the threshold.

**Scope.** The command covers the genome mean operation on supplied BAMs. Mapping, identity and alignment-length filters, other estimators and original study alignments are outside this implementation. P054 does not specify all coverage parameters. The [published summary](https://zenodo.org/records/17162544) includes a `cov` column. The available workflow does not establish that this column is unchanged CoverM output. Treat its checks as descriptive.

## Reproduce the software comparison

Use a Linux x86-64 host with Java 17 or later, Python 3.11 or later and SAMtools (tested with 1.19.2). Download the [original release](https://github.com/wwood/CoverM/releases/tag/v0.6.1) and use the versioned [sources and checksums](coverm/sources.json). For each entry in `fixtures`, append its path to `fixture_base_url` and place the unchanged file by basename in `bams/`. The verifier checks the executable and all 24 original BAMs before running. Neither software installation nor any study data transfer is part of the Java calculation.

```sh
python3 -I -B docs/literature/coverm/verify.py --jar build/cli/omicsmatic-0.4.1.jar \
  --coverm /path/to/coverm --bams bams --out comparison.json
```

Optionally add `--study mags_shallow_all.tsv` with the identified member of the Zenodo deposit. The separate descriptive check verifies the exact file, unique identifiers, coverage values, quality groups and cluster counts. A failed check stops the verifier before it writes a success record.

The [verifier](coverm/verify.py) compares headers, genome order and every mean at single precision. Eleven original files pass strict validation. Nine additional comparisons use temporary, explicitly sorted copies of the corresponding test files. The originals remain rejection cases, as do four examples with invalid alignment or mate coordinates. Further cases cover a 204-genome prefix table, explicit assignments, two samples, proper pairs, overlapping reads, short references, mixed CIGAR operations, flags and threshold boundaries.

In the pinned check, all 477 cells in 30 result matrices agreed with the release at single precision. Thirty-eight values were nonzero. Sixteen additional cases checked warnings, failures and absence of partial results. These comparisons cover the test inputs and options above.
