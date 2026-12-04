# RSeQC quality control for RNA alignments

The native Java `rseqc` command measures alignment quality, library strandness and read distribution from local SAM or BAM files. The three operations were compared with the original RSeQC 3.0.1 and 4.0.0 releases. Java users need the OmicsMatic JAR and a matching gene model for the two annotation-dependent operations. [RSeQC documentation](https://rseqc.sourceforge.net/)

```sh
java -jar omicsmatic.jar rseqc bam-stat --input sample.bam > mapping.tsv
java -jar omicsmatic.jar rseqc infer-experiment --input sample.bam --bed transcripts.bed --fail-above 0.30 > strandness.tsv
java -jar omicsmatic.jar rseqc read-distribution --input sample.bam --bed transcripts.bed > distribution.tsv
```

| Operation | What the values measure |
| --- | --- |
| `bam-stat` | Counts alignment records, using upstream filter priority for QC failure, duplicate, secondary, unmapped and low MAPQ flags. The remaining counts include mates, strand, splice junctions and proper pairs. Supplementary alignments can contribute. The default MAPQ cutoff is 30. |
| `infer-experiment` | Samples the first 200,000 usable alignments in file order by default. A usable read must pass the flag and MAPQ filters and overlap an annotated transcript span. The query starts at the alignment’s reference start and extends by its aligned query length. Opposite-strand transcript overlaps contribute to the failed-to-determine fraction. Reads with no overlap are excluded from its denominator. |
| `read-distribution` | Classifies the midpoints of the original tool’s CIGAR `M` blocks against BED12 coding exons, UTRs, introns and flanks. The historical code advances over soft clips and omits `=` and `X` blocks. An exact feature boundary is excluded from the midpoint query. Flank counts are cumulative over 1, 5 and 10 kb. |

For paired libraries, `first_fraction` corresponds to RSeQC’s `1++,1--,2+-,2-+` orientation and `second_fraction` to `1+-,1-+,2++,2--`. For single-end libraries they correspond to `++,--` and `+-,-+`. The distribution table reports full-precision tags per kb using the historical denominator of feature length plus one.

## What the papers reported

The T-cell study used RSeQC 3.0.1 alongside FastQC and MultiQC. Its bulk RNA-seq methods name the package and leave its individual QC commands unspecified. The three available operations provide per-sample QC for that workflow. [Nature study](https://doi.org/10.1038/s41586-024-08314-y)

The cartilage study used RSeQC 4.0.0 and reported excluding samples when more than 30% of reads failed its strandness check. With `--fail-above 0.30`, OmicsMatic flags samples strictly above that threshold using the unrounded failed-to-determine fraction. This is an explicit interpretation of the published criterion. The authors also applied RNA integrity, uniquely mapped read, genomic feature, intronic/rRNA and library size criteria. They attributed 77 exclusions to their combined criteria. The manuscript code download returned a TLS hostname error during review, so the original sample-level decisions remain unverified. [AJHG study](https://doi.org/10.1016/j.ajhg.2024.10.019)

## Validation

Four public Geuvadis chromosome X alignment files contained 402,538 records. Both historical releases agreed with Java on all 15 alignment counters, all ten feature rows and all strandness fractions at upstream reporting precision. There were 378,526 usable alignments for the default strandness estimates and 500,755 alignment blocks for read distribution. The failed fraction ranged from 7.57% to 10.6%. These public benchmarking samples are separate from the cartilage cohort.

The qualification script runs 32 public-sample comparisons and 40 controlled comparisons against the original tools. Controls include mixed and single-end libraries, no usable reads, clipped and spliced alignments, case-sensitive reference names, nonstandard mapping cutoffs and small sample limits. Reproduction uses Python 3.12, pysam 0.23.3, bx-python 0.13.0, NumPy 1.26.4 and pyBigWig 0.3.23 with both original RSeQC source releases. The source digests and expected reference generations are recorded. [Comparison results](literature/rseqc-studies/QUALIFICATION.json) · [Pinned references](literature/rseqc-studies/REFERENCE-GCS.json) · [Comparison script](../tools/literature/rseqc_studies/qualify.py)

## Warnings and required actions

- **Unknown strandness** produces `NA` fractions and threshold status. For zero usable alignments, check chromosome names, assembly, annotation and MAPQ. For mixed layouts, analyze the single-end and paired-end libraries separately.
- **Exceeded strandness threshold** produces a warning and `exceeds_threshold=true`. Review the remaining study criteria before excluding a sample. The threshold applies to usable alignments. It is possible for many input reads to lack an overlapping transcript.
- **Read-distribution tags and bases have different denominators.** A spliced read can contribute multiple tags. Overlapping UTRs or upstream/downstream flanks can leave tags unassigned. Supply independent rRNA measurements if applying a combined intronic/rRNA exclusion rule.
- **Malformed annotations or unreadable alignments** produce exit 2 on stderr. Fix the indicated file and rerun. Strandness accepts plain BED6 or BED12. Distribution requires plain BED12 with ordered exon blocks and valid coding boundaries.
