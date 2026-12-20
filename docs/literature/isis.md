# Align reads from a human cancer panel

Use `clone-tracking isis` for a Java implementation of the banded Smith–Waterman step on human MiSeq amplicon reads. It takes a human panel manifest and FASTQ, reports each mate’s decision and writes an indexed BAM. It needs no Illumina installation.

**Original Isis execution and study replication are skipped.** [R006](https://www.nature.com/articles/s41588-024-01929-x) used a custom 80-gene panel, MiSeq and Isis with hg38. The [supplement, pages 10–11](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10) gives no Isis release, exact manifest or scoring settings. A reproduction needs those details and authorized access to the study inputs. The earlier [79-gene study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5628133/) used hg19. Keep its coordinates and the separate [Tapestri single-cell analysis](tapestri.md) apart from the R006 targeted sequencing analysis.

## Before running

Obtain the original tab-separated manifest and demultiplexed FASTQ with synthetic probe leaders still present. Keep reads, names, BAMs, decision tables and manifests private. Use a fresh output directory. The settings here illustrate a comparison. Verify them for your panel.

```sh
java -Xmx3g -jar omicsmatic.jar clone-tracking isis --input R1.fastq.gz --mates R2.fastq.gz --manifest panel.txt --build hg38 --layout read1 --profile truseq --out paired
java -Xmx3g -jar omicsmatic.jar clone-tracking isis --input R2.fastq.gz --read 2 --manifest panel.txt --build hg38 --layout read1 --profile msr22 --out second
```

* Select `--mates` for synchronized R1 and R2 files or `--read 1` or `--read 2` for single-file analysis. Use four-line Phred+33 FASTQ with A/C/G/T/N, plain or gzip with a `.gz` extension. The maximum read length is 4,096. The first name token must agree between mates after removing /1 and /2. Mate annotations must agree with file order. Pairing uses record order, never a join by read name. Use the ordinal in the table when names repeat.
* Choose `--build hg19` or `--build hg38` for the supplied manifest. Positions are one-based and inclusive. Use chromosomes chr1–chr22, chrX and chrY. The BAM dictionary uses UCSC [hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes) or [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes) lengths. The command checks declared Build ID and Species if present. It does no coordinate conversion or genome-wide search.
* Inspect the `[Targets]` strand and sequence on both strands against your reference. Select `--layout read1` when the target sequence follows R1 and `--layout read2` when it follows R2. A minus target stores the reverse complement of the reference insert. Layout determines which probe lies on the genomic left. A wrong convention can shift coordinates even for an exact sequence match.

The optional `[Header]` is ignored. Column order is arbitrary. Use the following fields in the two tab-separated blocks.

| Block | Required fields | Interpretation |
| --- | --- | --- |
| `[Probes]` | Target ID, ULSO Sequence, DLSO Sequence | Unique ID per probe pair. Use A/C/G/T. |
| `[Targets]` | TargetA, TargetB, Target Number, Chromosome, Start Position, End Position, Probe Strand, Sequence | TargetA supplies ULSO and TargetB supplies DLSO. The interval includes both probes. Sequence contains the intervening bases only. Use + or - for Probe Strand. |

Each probe and insert sequence is limited to 4,096 bases. Keep off-target rows and distinct target numbers. A match to the same chromosome alone cannot resolve a pair.

## Choose a historical comparison

The first read starts with the reverse complement of DLSO. The second starts with ULSO. Prefix comparison allows substitutions only. After the leader, local alignment runs against the corresponding target sequence in read orientation. The implementation uses integer scores scaled by 10,000 to preserve the printed decimals.

| Profile | Documented behavior used |
| --- | --- |
| `truseq` | [TruSeq Amplicon 1.1, pages 4 and 21](https://support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/basespace/truseq-amplicon-app-user-guide-15055857-b.pdf#page=21) names Isis 2.4.60.20. Allow at most one leader mismatch, a maximum 25-base indel and at most three indel events. Also see [workflow guide page 6](https://support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/miseqreporter/miseq-reporter-truseq-amplicon-workflow-guide-15042314-01.pdf#page=6). |
| `msr22` | [MiSeq Reporter v2.2, pages 8–10](https://support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/miseqreporter/miseqreporter_v2.2_theoryofoperation_15038604_c.pdf#page=8) allows up to five leader mismatches only when none matched within one. Maximum indel length is 10. Apply the substitution and internal clipping checks below. |

**Implementation assumptions.** Both profiles use the v2.2 scores of +10 for a match, −9 for a mismatch, −15 for the first base of a gap and −6.6667 for each additional base. The guide leaves the exact traceback policy, band geometry and several clipping details unspecified. The chosen band extends the stated indel limit on each side of the leader-adjusted diagonal. The first maximal cell wins within a target. Traceback favors a diagonal on equal scores and repeat gaps shift left within flanking matches in reference orientation. Ambiguous N bases count as mismatches.

For `msr22`, internal clipping counts leading bases after the prefix and trailing bases up to the remaining target length. Reject internal clipping above 10% of the full read. Above 30 insert bases, reject substitutions above 4% of aligned plus internally clipped read bases. For shorter inserts, count aligned substitutions plus leader errors against 10% of the entire read. The opposite probe is not separately scored as a linker. Compare both profiles when the original settings are unknown.

Score each mate independently. A tie across targets is ambiguous. Reject an ineligible top hit without promoting a lower-scoring one. Both top hits must pass on the same manifest row to set the proper-pair flag. **Check competing targets even for proper pairs.** Read-through into the other probe can favor a longer, overlapping target.

## Inspect the output

**Read `WARNINGS.md` and `analysis-status.json` before continuing.** The manifest records options and input hashes. These research checks cannot establish clinical validity, call variants or reproduce proprietary mapping qualities.

| Result | Required action |
| --- | --- |
| Exit 0 with warnings | Inspect `summary.tsv`, `reads.tsv` and `coverage.tsv`. Check the count of competing candidates, probe and alignment failures, unresolved pairs and per-target counts. In a tie, diagnostic values describe the first best hit. Target assignment remains empty. |
| `NO_RESULT` | No reads mapped. Stop downstream analysis and check leader retention, panel identity, orientation and profile. |
| Exit 3, `SKIP3` | Restore missing files or skip this analysis. |
| Exit 2, `FAIL2` | Fix the specified format, assembly, manifest, options or mate-order problem before retrying with a new output path. |

Keep `reads.bam` and `reads.bai` together. Mapped reads use reference-oriented CIGAR and sequence, soft-clipped overhangs, edit distance NM and one-based manifest row ZR. Unmapped reads have a ZF reason. MAPQ 255 means unavailable. The TSV score is the local alignment score. Do not substitute the historical BAM AS tag for it. Downstream analyses that need calibrated mapping quality, vendor tags, variant calls or quality-controlled patient results require separate validation.

## Reproduce the checks

Use Python 3.11 or later with its standard library. The first command fetches only pinned public controls into a new directory. Check the [UCSC chain notice](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/README.txt) for applicable use and retain it with the chain. With local copies, start at the second command. If download or verification is unavailable, skip the independent comparison and report the results as unverified.

```sh
python docs/literature/isis/fetch.py --out controls
python docs/literature/isis/fetch.py --verify controls
python docs/literature/isis/verify.py --inputs controls --jar omicsmatic.jar --out checks.json
```

**Historical replay.** The [archive comparison](isis/archive.py) checks six [Illumina Pisces fixtures](https://github.com/Illumina/Pisces/tree/be8830fbffc15425335e42bcdb016328bf1fe484). It uses only the 6,220 mapped records, with 622 distinct sequences and 2,047 distinct names. It excludes 138,028 unmapped records. Each mate is tested separately. Original positions, CIGAR operations and edit distances are checked against UCSC hg19 segments. Three fixtures use shifted test coordinates. Add 116,376,800 in the two MET edge fixtures and 115,258,720 in small_S1 to compare with hg19. These offsets apply only to those pinned files.

The target bounds and probe consensus come from the archived records themselves. The [reference check](isis/fetch.py) also maps seven intervals through the UCSC chain and compares all 27,155 bases against independently downloaded hg38 sequences. The corresponding hg38 replay tests coordinate projection. It has no original hg38 Isis result for comparison. Neither replay estimates accuracy on new samples.

| Profile | Exact archived placements | Rejected at probe | Aligned with differences |
| --- | ---: | ---: | ---: |
| `truseq` | 6,187 | 26 | 7 |
| `msr22` | 6,205 | 6 | 9 |

Exact means matching target, chromosome, strand, one-based position, CIGAR and edit distance. Counts are the same for the two coordinate systems. The report lists each discrepancy type per fixture. Several can apply to one record.

**Separate panel control.** The [pair comparison](isis/panel.py) uses synthetic FASTQ generated from [Illumina AFP1 15032433 B](https://support.illumina.com/content/dam/illumina-support/documents/downloads/productfiles/truseq/truseq-amplicon-cancer-panel-manifest-AFP1-15032433-b.zip), a different hg19 cancer panel. Nine overlaps spanning 1,214 bases support the `read1` layout. The comparator independently scores competing targets, checks the output BAM and index and reports disagreements with the generating row. It checks both orientations across 225 target rows, including eight with different TargetA and TargetB IDs.

| Synthetic input | Reads assigned to intended row | Tied | Assigned elsewhere | Proper pairs |
| --- | ---: | ---: | ---: | ---: |
| Leader and insert | 446 / 450 | 4 | 0 | 222 / 225 |
| Also includes the opposite probe | 442 / 450 | 0 | 8 | 218 / 225 |

A passing report verifies these outcomes, including the discrepancies. It does not certify the study workflow or interchangeability with another release.
