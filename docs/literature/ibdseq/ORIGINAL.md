# Detect IBD and HBD segments

`ibdseq detect` runs Brian L. Browning’s IBDseq r1206 on diploid GTs. It reports identity-by-descent (IBD) segments between individuals and homozygosity-by-descent (HBD) segments within individuals. The complete OmicsMatic JAR includes the engine. The source caller accepts multiallelic VCF markers and ignores genotype phase. [IBDseq release](https://faculty.washington.edu/browning/ibdseq.html) · [Method paper](https://doi.org/10.1016/j.ajhg.2013.09.014)

```sh
java -jar omicsmatic-0.4.1.jar ibdseq detect \
  --vcf cohort.vcf.gz --chrom 22:20000000-24000000 \
  --threads 4 --heap-mb 4096 --out cohort-chr22
```

Supply a plain or `.gz`-compressed VCF and a new output directory. The original caller processes one chromosome per invocation and selects the first chromosome by default. The optional `--chrom` interval can be closed or open-ended, such as `22:-21000000` or `22:23000000-`. Multiple threads can change segment row order. [Original manual](https://faculty.washington.edu/browning/ibdseq/ibdseq.07Nov13.pdf)

| Option | Default | Upstream meaning |
| --- | --- | --- |
| `--exclude-samples`, `--exclude-markers` | None | One ID per line. Markers also accept CHROM:POS. |
| `--min-alleles` | 2 | Minimum count of observed copies of the second most frequent allele. A homozygote contributes two copies. |
| `--ibd-lod`, `--ibd-trim` | 3, 0 | Minimum segment LOD and threshold for trimming each end. The reported LOD is the before-trimming score. |
| `--error-max`, `--error-prop` | 0.001, 0.25 | Allele error rate is the smaller of the maximum and the minor-allele frequency times the proportion. |
| `--r2-window`, `--r2-max` | 500, 0.15 | Sliding window size in markers and maximum squared minor-allele dosage correlation. |
| `--threads`, `--debug` | 1, false | Original thread count and debug argument. |
| `--heap-mb`, `--timeout-seconds` | JVM default heap, unlimited time | Resources for the isolated child JVM. |

The manual describes `minalleles` in terms of carriers. The released source counts both allele copies of every diploid genotype in `MarkerData` and filters on that count in `VcfMarkerData`.

### Outputs and recovery

The original `segments.ibd` and `segments.hbd` files have eight tab-separated fields without a header. The fields are first sample, first haplotype, second sample, second haplotype, chromosome, inclusive start, inclusive end and LOD. Unknown IBD haplotypes have index 0. HBD haplotypes have indices 1 and 2. `segments.r2.filtered` contains the first five VCF fields of markers identified as correlated. `segments.log` reports original filtering and segment statistics. `caller.log` retains upstream console diagnostics. The manifest records input and engine hashes, options and segment counts.

**Exit 3 (SKIP3)** identifies a missing input, Java launcher or bundled caller. Restore the named input or reinstall the complete application. **Exit 2 (FAIL2)** identifies invalid options, malformed inputs, a timeout or upstream failure. Read `WARNINGS.md` and `caller.log` before retrying in a new output directory. A completed run with zero segments preserves the empty tables and gives an explicit warning.

### Packaging and validation

The build compiles the authors’ intact source archive into an isolated Java 8 JAR and includes the Apache 2.0 license and the Broad Institute’s MIT notices. All 66 original class names are present. The application also exposes the source-identical, standalone `ibdseq.IbdScorer` for native calculations. Gradle’s `ibdseqJar` target builds the engine and `executableJar` builds the complete application. [Pinned source and individual file hashes](ORIGINAL-SOURCE.json) · [Publisher’s binary](https://faculty.washington.edu/browning/ibdseq/ibdseq.r1206.jar)

The publisher’s binary and the packaged command returned the same segment rows, correlated-marker rows and filtering statistics for 99 CEU individuals across 110,940 measured biallelic sites on GRCh37 chromosome 22. Rows were sorted for comparison because worker threads can emit segments in a different order. The original ordering and its digest are preserved for each run. [Genotype reference](../ibd-tools/REFERENCE-GCS.json) · [Comparison and exact options](ORIGINAL-COMPARISON.json) · [Private study-result archive receipt](ORIGINAL-RETENTION.json)

| Analysis | IBD segments | HBD segments | Markers excluded by LD |
| --- | ---: | ---: | ---: |
| Defaults, 20–24 Mb | 304 | 21 | 13,025 |
| Sample and marker exclusions, stricter LD filter and segment trimming | 367 | 11 | 1,983 |
| End of interval with LD filtering disabled | 28,120 | 998 | 0 |
| High-LOD negative control | 0 | 0 | 2,317 |
