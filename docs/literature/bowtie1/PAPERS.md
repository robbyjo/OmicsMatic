# Bowtie 1 in the 250-paper catalog

Two articles explicitly used Bowtie 1. P001 used release 1.3.1 to remove ribosomal reads and align the remaining worm ribosome footprints. P124 used release 1.0.0 to align trimmed ATAC-seq reads to hg38, with two mismatches allowed, best-stratum reporting and suppression of reads with multiple best placements. P124 also used Bowtie 2 in a separate analysis. Across all 250 frozen articles, 36 named either Bowtie family in a canonical paragraph. Two additional Bowtie 2 attributions belong to P050 and P102. [P001](https://doi.org/10.1038/s41586-025-10058-2) · [P124](https://doi.org/10.1038/s41588-023-01554-0) · [P124 historical release and matched-pair control](HISTORICAL.md) · [Bowtie 1 source audit](SOURCE-ROLES.json) · [Bowtie 2 source records](BOWTIE2-ROLES.json)

## P001 reference and alignment

The authors released the actual WBcel235 transcript FASTA in their December 2025 Zenodo archive. It contains 20,145 longest coding isoforms and 25,698,117 bases, including 21 bases on either side of each coding region. All 20,145 sequences match the original GEO codon table by transcript ID. The FASTA lists them in a different order. This establishes the source for the earlier riboWaltz reconstruction. The archive contains 65 substantive files, including 25 R scripts and R histories. Its R code covers downstream analysis and figure generation. The original rRNA collection, Bowtie commands, per-read alignments and run-specific footprint offsets were absent from that release. The R scripts compute within-transcript replicate correlations for binding-site selection. We found no script for the pooled-codon scatterplot in Extended Data Fig. 1i, whose printed coefficient differs slightly from the deposited-count recalculation. [Author archive](https://doi.org/10.5281/zenodo.17886707) · [Source inventory](STUDY-SOURCES.json) · [Earlier riboWaltz comparison](../ribowaltz/PAPERS.md)

GEO gives the 3′ linker and the original Cutadapt 1.4.2 release. After removing that linker and one 5′ base, the authors depleted rRNA and aligned retained reads with `-y -a -m 1 -v 2 --norc --best --strata`. These flags retain one forward placement only when the best mismatch stratum contains a single placement. The RNA-depletion flags were unspecified. We used 22 annotated rRNA transcripts from Ensembl release 114, searched both strands with at most two mismatches, and discarded post-trimming reads below 15 nt. Users with the authors’ depletion index and settings can supply them to `bowtie1 ribo-align`. [GEO library processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8196128) · [Package usage](RIBO-ALIGN.md) · [Trimming census](STUDY-TRIMMING.json)

## One complete wild-type sequencing run

SRR28617935 supplied 41,341,666 reads from wild-type biological replicate 2. Following trimming and the stated length floor, 38,129,384 reached Bowtie. The direct 1.3.1 rRNA pass removed 29,369,024 reads. Of the remaining 8,760,360 reads, 4,804,455 had a unique best forward transcript placement, 636,050 had multiple best placements, and 3,319,855 had no transcript placement within the mismatch limit. The second sequencing run contributing to the same deposited replicate, SRR28617934, contains another 69,479,410 records. [ENA sequencing run](https://www.ebi.ac.uk/ena/browser/view/SRR28617935) · [GEO biological replicate](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8196128) · [Exact reference recovery](STUDY-REFERENCES.json)

Every record in the direct rRNA SAM, retained FASTQ, transcript SAM and two transcript rejection files matched the packaged result by input read ID. The packaged BAM independently decoded to the same 4,804,455 transcript alignment records, including allele mismatches, sequences, qualities and optional SAM tags. All per-length counts also agreed. Of these transcript reads, 4,482,945 had no mismatch to the author reference, 235,093 had one and 86,417 had two. [Full read-level comparison](STUDY-COMPARISON.json) · [Mismatch totals](STUDY-CODONS.json)

The first 100,000 post-trimming reads give a measured sensitivity to the unknown rRNA mismatch limit. The original executable and the packaged workflow agreed on every rRNA SAM record at each limit. [Sensitivity comparison](STUDY-SENSITIVITY.json)

| Maximum rRNA mismatches | Reads removed as rRNA | Unique transcript placements |
| ---: | ---: | ---: |
| 0 | 73,347 | 12,492 |
| 1 | 76,754 | 12,461 |
| 2 | 76,988 | 12,448 |
| 3 | 77,257 | 12,411 |

The published WT2 table contains 10,193,375 A-site counts in 8,566,039 codon cells. The single sequencing run’s gene-level counts correlated with the published two-run counts at Pearson *r* = 0.947543 over all 20,145 genes. Restricting to the 1,473,514 uniquely mapped 27–31-nt footprints increased *r* to 0.997951. At individual codons, using 5′ P-site offsets of 11 or 12 nt and assigning A sites three bases downstream gave *r* = 0.733918 and 0.591640. Respectively, 96.61% and 90.60% of those footprints landed on a codon with positive deposited counts. The paper shows those two offsets in other wild-type libraries. The observed difference quantifies sensitivity to footprint assignment. The original numerical settings and the second lane are needed for a full biological replicate replay. [All gene and codon results](STUDY-CODONS.json) · [Figure offset measurements](../ribowaltz/STUDY-FIGURE.json)

The packaged transcript-coordinate BAM also fed directly into the project's riboWaltz offset estimator. Using 5′ inference on these 27–31-nt WT2 footprints gave length-specific P-site offsets of 11, 12, 12, 10 and 14 nt, respectively. Adding three bases to place the A site yielded 1,386,322 of 1,473,514 placements (94.08%) on a positive deposited codon. Across the entire published codon grid, *r* was 0.700979. This estimates offsets from the measured lane independently of the fixed-offset scenarios and the authors’ unpublished per-lane settings. [BAM handoff and codon check](STUDY-BAM-HANDOFF.json)

## Reproduce the comparison

Use a fresh directory with Python 3.11 or later, Bowtie 1.3.1, samtools, Java 21 and an original Cutadapt 1.4.2-compatible Python 2.7 interpreter and compiler. The deposited-source script checks the exact previously archived study inputs using the configured Google Cloud CLI. The complete FASTQ can be restored with the command in the reference manifest or downloaded from ENA with the source verifier. Replace the four absolute paths below. The packaged command validates the supplied JAR digest before it runs. [Reference manifest and restore commands](STUDY-REFERENCES.json)

```bash
set -euo pipefail
TOOLS=/absolute/path/to/checkout/tools/literature/bowtie1
STAGE=/absolute/path/to/new-study-directory
JAR=/absolute/path/to/omicsmatic-0.4.1.jar
PY2=/absolute/path/to/python2.7
JAR_SHA=4f7385fbee747158ac9c2bc2912e37d44c338e8def3405f8716d15307f0c75e8
mkdir "$STAGE"
cd "$STAGE"
python3 -B "$TOOLS/study_sources.py" .
python3 -B "$TOOLS/study_fetch.py" full
mkdir direct-index prep
bowtie-build refs/rrna.fa direct-index/rrna
bowtie-build refs/transcripts.fa direct-index/transcripts
tar -xzf refs/cutadapt-1.4.2.tar.gz -C prep
(cd prep/cutadapt-1.4.2 && "$PY2" setup.py build)
python3 -B "$TOOLS/study_trim.py" . full/SRR28617935.fastq.gz --python2 "$PY2"
python3 -B "$TOOLS/study_direct.py" .
bash "$TOOLS/study_package.sh" . "$JAR" "$JAR_SHA"
python3 -B "$TOOLS/study_codons.py" .
python3 -B "$TOOLS/study_compare.py" . --jar "$JAR"
python3 -B "$TOOLS/study_sensitivity.py" . --jar "$JAR"
python3 -B "$TOOLS/study_handoff.py" . --jar "$JAR"
```
