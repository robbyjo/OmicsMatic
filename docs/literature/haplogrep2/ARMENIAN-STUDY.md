# P180 Armenian mitochondrial haplogroups

Both publicly released Mallick comparators in the study's 36-person whole-genome worksheet reproduced their exact published mitochondrial haplogroup. The result held across two independent dominant-allele consensus settings and all three tested HaploGrep 2 versions. The six packaged classification reports were byte-identical to their direct original counterparts. The worksheet also contains 34 newly sequenced participants. Their individual lineages were outside this reanalysis. [P180 and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/) · [Aggregate results](ARMENIAN-STUDY.json)

## Which samples and reads were available

The Simons Genome Diversity Project lists precisely two Armenian records in its original sample metadata. Both have the fully public release designation X. Both Illumina sample identifiers matched the two Mallick rows of the P180 WGS worksheet, the SGDP-to-ENA record and the BAM read-group sample field. The SGDP laboratory extracted MT reads after BWA-MEM alignment against the complete hs37d5 nuclear, mitochondrial and decoy reference. The two complete MT-only BAMs totalled 64,776,021 bytes. Bounded HTTP range requests read those BAMs and the enclosing tar member headers, totalling 65,002,837 bytes from the 47,634,698,240-byte archive. [SGDP source, sections A and AA2](https://reichdata.hms.harvard.edu/pub/datasets/sgdp/) · [P180 WGS worksheet](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739871.1/mmc2.xlsx)

For P180's 34 newly sequenced participants, the authors deposited paired FASTQs under PRJEB78867. An ENA processed-analysis search returned zero records. The two released downsampled genotype VCFs and the Illumina marker table contained zero mitochondrial loci on complete coordinate scans. The two verified SGDP controls permit direct downstream comparisons using complete mitochondrial read coverage. A FASTQ prefix from a different participant would require its own coverage assessment and competitive human whole-genome alignment to address nuclear copies of mitochondrial DNA. [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJEB78867) · [Figshare data checks](ARMENIAN-DEPOSIT.json)

## Reanalysis and uncertainty

Both settings used SAMtools simple consensus, counted insertions and deletions, and excluded unmapped, secondary, supplementary, duplicate and quality-failed reads. Low-agreement positions were retained as unknown. The first setting used the study's mapping-quality floor of 20. The study itself describes GATK variant calling. Our consensus and sensitivity settings were independently selected for this benchmark. Whole-genome competitive mapping and mapping-quality filters mitigate ambiguity from nuclear mitochondrial copies. A consensus represents the dominant allele at an adequately supported position and does not quantify low-level heteroplasmy.

| Setting | MQ / BQ | Minimum depth / agreement | Reference positions meeting depth | Median per-base depth across the two comparators | Unambiguous consensus bases / emitted bases |
|---|---:|---:|---:|---:|---:|
| P180 mapping-quality floor | 20 / 20 | 10 / 75% | 33,138 of 33,138 | 2,097–2,468 | 33,138 / 33,139 |
| Stricter sensitivity check | 30 / 30 | 20 / 90% | 33,138 of 33,138 | 1,880–2,256 | 33,134 / 33,138 |

The depth denominator is 16,569 reference positions per person. Insertions and deletions can change the number of emitted bases. Each person's consensus differed slightly between settings. The two maternal-lineage labels were stable in every comparison. The analyses used the bundled rCRS Build 17 and Kulczynski metric in 2.1.16, 2.1.25 and 2.4.0. P180 names HaploGrep 2 and leaves the patch and settings unspecified. Per-person reads, consensus sequences, labels and comparison outputs are retained on the authorized analysis host.

## Repeat from public sources

Use an empty private directory. Acquire the official P180 Table S1 workbook as `P180-Table-S1.xlsx` in that directory, verify its SHA-256 in the aggregate receipt, and retain the three byte-verified original engines at `RUNTIMES/VERSION/haplogrep.jar`. The fetcher verifies the public-release category and requests precisely the two complete archive members. It writes their offsets, checksums and the source identity ledger privately. The comparator checks the local BAMs and workbooks, builds BAM indices if needed, runs both consensus settings, and compares each original and packaged report.

```sh
python3 tools/literature/haplogrep2/armenian_study_fetch.py --private-root PRIVATE/SGDP
python3 tools/literature/haplogrep2/armenian_study.py --private-root PRIVATE \
  --jar /absolute/path/to/omicsmatic.jar --sha256 EXPECTED_PRODUCER_SHA256 \
  --runtimes /absolute/path/to/haplogrep2 --run-name new-run --record ARMENIAN-STUDY.json
```
