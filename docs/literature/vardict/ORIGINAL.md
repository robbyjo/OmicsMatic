# Original VarDictJava calibration

The VarDictJava authors provide two small coordinate-sorted human Colo829 BAMs, their indexes, and three expected caller tables. The expected somatic test names the files in the order `Colo829-18_S3-sort.bam|Colo829-19_S4-sort.bam`. We preserved that order for the tumor/normal interface. The BAM headers identify the two read groups but do not independently establish specimen diagnoses. [Original integration tests](https://github.com/AstraZeneca-NGS/VarDictJava/tree/a7f4e77a118e6bc8bfb96f57237e3dbeca823ad9/testdata/integrationtestcases) · [Released BAMs and indexes](https://github.com/AstraZeneca-NGS/VarDictJava/tree/a7f4e77a118e6bc8bfb96f57237e3dbeca823ad9/src/test/resources/com/astrazeneca/vardict/integrationtests)

We used the complete hg19 chromosome 1 FASTA, with 249,250,621 bases. All 88,449 base comparisons across the four chr1 reference segments distributed by the VarDictJava authors agreed with UCSC. The original caller reproduced every field and row in each ordered expected table. The three cases cover single-sample pileup (261 rows), paired calling (17 rows) and amplicon calling (5 rows). [UCSC sequence](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr1.fa.gz) · [Author reference segments](https://github.com/AstraZeneca-NGS/VarDictJava/blob/a7f4e77a118e6bc8bfb96f57237e3dbeca823ad9/testdata/fastas/hg19.fa.csv)

Separately, all four normal CLI runs were compared with independent invocations of the original Java caller, original R significance test and original Perl VCF converter. The ordinary single-sample command uses the 0.01 default and leaves the optional pileup switch off. The P036 profile uses the authors’ two separate thresholds and their pileup settings, applied to the three released hg19 fixture regions. [P036 author workflow](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/duplex_nf/DuplexPipe/modules/vardict.nf#L19-L24)

| Fixture and mode | Original caller rows | R-tested rows | Filtered VCF records | FILTER=PASS |
| --- | ---: | ---: | ---: | ---: |
| Single | 8 | 8 | 8 | 2 |
| Paired | 17 | 17 | 16 | 8 |
| Amplicon | 5 | 5 | 4 | 4 |
| P036 settings on the fixture regions | 1,397 | 1,397 | 1,320 | 45 |

The checks compare the SHA-256 of every original caller and R-tested byte to the normal entry point, then compare the complete VCF files byte for byte. This includes sample order, indels, depth and allele counts, microsatellite annotations `MSI` and `MSILEN`, filter labels and the original source header. A separate sensitivity check enabled the release’s experimental Java `--fisher` option, bypassed the R test and used the same Perl converter. Its complete VCFs agreed with the ordinary R route for all 28 single, paired and amplicon records on these fixtures. [Numerical and status checks](ORIGINAL-COMPARISON.json)

**Interpreting the calibration.** P036’s pileup profile can emit reference observations as well as filtered or passing allele records. These records do not measure study mutation burden. The historical P036 analysis used human GRCh38 data, its own sequencing and an additional cohort-wide eligibility and site filter. The released caller fixtures have no independent truth labels for biological sensitivity or specificity. P056 and P165 report mouse amplicon use, while this calibration uses human reference sequence and the released human BAMs. [Project workflow and study scope](WORKFLOW.md)

## Reproduce the comparison

Start in the OmicsMatic source tree on Linux with Java, Rscript, Perl, Python 3 and samtools available. Set `JAR` to the packaged OmicsMatic JAR. The source comparison requires a new work directory. All twelve public inputs can be restored using the commands in the receipt or downloaded directly using the first command below. [Reference versions and restore commands](REFERENCE-GCS.json) · [Runtime installation](RUNTIME.md)

```sh
python3 -B tools/literature/vardict/references.py sources
python3 -B tools/literature/vardict/setup_runtime.py --install --archive sources/VarDict-1.8.3.zip
python3 -B tools/literature/vardict/qualify.py original sources verified-work
python3 -B tools/literature/vardict/qualify.py packaged sources verified-work \
  --jar "$JAR" --report ORIGINAL-COMPARISON.json
```

The two public BAMs, UCSC FASTA and golden output files remain byte-identifiable by their original checksums. The verifier stops at the failing stage if an expected table, intermediate hash, complete VCF, sample column or run status differs. Inspect the stage-specific logs under the work directory before interpreting such a run.
