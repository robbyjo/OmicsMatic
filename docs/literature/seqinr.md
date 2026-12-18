# Transcript retrieval and junction support

[P223](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339655/) used custom GENCODE annotations, featureCounts junction counts and seqinr for sequence retrieval and analysis. The paper does not name its seqinr functions, application version or GENCODE release. The Java comparison uses [seqinr](https://cran.r-project.org/package=seqinr) 4.2-36, available before publication. The junction mapping and support calculations are separate study operations. They do not run an aligner, count raw reads, estimate MRSD or assign clinical significance.

**Review WARNINGS.md and analysis-status.json.** SKIP3 means restore the named files when allowed or skip that analysis. FAIL2 means correct the input, options or file permissions and choose a fresh output directory. NO_RESULT indicates no matching transcripts or no junction groups. Preserve missing IDs and compare reference versions. Never interpret missing counts as observed zeros.

```sh
java -jar "$JAR" seqinr analyze --ids ids.tsv --fasta transcripts.fa.gz --names gencode --out composition
java -jar "$JAR" seqinr support --measurements measurements.tsv --out measured
java -jar "$JAR" seqinr junctions --ids ids.tsv --gtf annotation.gtf.gz --counts sample.jcounts \
  --sample sample.bam --cohort C1 --out mapped
```

## Inputs and results

Use UTF-8 files. Tables have tab-separated headers. Plain and gzip-compressed files are accepted with the .gz suffix. All three commands run locally in Java. Each output directory must be new.

* **analyze** takes a unique one-column transcript list with header transcript. The default naming mode uses the first FASTA word as in seqinr. With --names gencode only the first pipe-delimited field is used. The selected records are summarized in transcripts.tsv in request order. IDs must match exactly. For unmatched versioned ENST IDs, available alternatives are reported without borrowing their measurements. Duplicate selected records and embedded whitespace in selected sequences are rejected.
* Length counts all characters. Default GC uses only A, C, G and T. The exact option also counts S and W, then weights ambiguous alternatives by observed frequencies as in seqinr. Missing denominators produce NA. GC1, GC2 and GC3 refer to offsets starting at the transcript's first character, with untranslated regions retained. Out-of-range offsets are NA. No coding phase is inferred.
* **support** expects columns cohort, gene, transcript, junction and reads. Use one-based contiguous ordinals and nonnegative integer counts. Include every junction, including measured zeros. The last ordinal cannot prove that the trailing part of a transcript is complete. support.tsv gives the median and the fraction with eight or more reads per transcript and cohort. The supported column uses at least 75%. The strict_supported column uses more than 75%. Both are provided because the article uses both formulations. They differ exactly at three quarters.
* **junctions** uses exact versioned transcript IDs and exon boundaries from a matching GTF. Provide the exact sample column name in the featureCounts .jcounts table. The mapper follows transcript order including reverse-strand exons. Review mapping.tsv for assignments, single-exon exclusions and strand information. An absent measured junction is an error unless you explicitly supply --absent-zero true after verifying that the export omits zero counts. Unstranded observations can support more than one isoform. Summing per-transcript totals would double-count shared junctions.

## Reproduce the comparisons

See the [source files, releases, sizes and checksums](seqinr/sources.json). Use an empty working directory with the original mmc2.xlsx workbook from the article. With Python 3.11 or newer and zlib, set D to the absolute path of the seqinr directory beside this guide. Set JAR to the absolute path of the OmicsMatic JAR.

```sh
python3 -I -B "$D/extract.py" --workbook mmc2.xlsx --out study
java -jar "$JAR" seqinr support --measurements study/measurements.tsv --out measured
```

The extractor selects Tables S11 and S21 and preserves the published junction numbers. All 51 transcript medians and support calls matched across 690 measurements. S11 has 18 supported transcripts out of 21, or 17 out of 20 after excluding the IL1RN positive control. S21 has 27 out of 30. Both threshold conventions agreed on these data.

For the independent comparison also supply the GENCODE v26 annotation GTF and v26 and v45 transcript FASTAs in their original compressed files, alongside the workbook. Use an R library containing seqinr 4.2-36 with its dependencies, including ade4 and segmented. If installation is restricted, skip this comparison. The Java operations do not require R.

```sh
python3 -I -B "$D/verify.py" --jar "$JAR" --inputs "$PWD" --out comparison.json
```

GENCODE v26 matched all 51 transcript IDs. Release 45 matched 16 exactly, contained different versions for 30 and lacked five. Java lengths agreed with the R package for all exact matches. The largest absolute GC difference was below 5.1 × 10⁻¹⁶.

**Coordinate limitation.** The workbook gives junction numbers without genomic coordinates. Even with matching transcript IDs, 20 of the 51 junction totals differ from v26. Do not join these counts to v26 by ordinal. The verifier tests mapping separately using generated values on 546 v26 junctions, including 307 on the reverse strand, with a second sample column and permuted rows. It records the 20 discrepancies in the report. This comparison cannot establish which custom annotation the study used.
