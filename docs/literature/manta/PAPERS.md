# Manta in the 250-paper catalog

Leeman-Neill and colleagues used Manta 1.4.0 to find somatic rearrangements involving BCL2 and MYC in longitudinal follicular lymphoma (FL) and double-hit lymphoma (DHL). They applied the default initial filters and manually screened calls in IGV 2.7.2. Their sequencing script maps to GRCh38.d1.vd1. A search of all 250 hash-verified full texts found one application, P089, in methods paragraph 33 and reference 72. [Primary publication](https://doi.org/10.1038/s41588-023-01561-1) · [Source-role audit](SOURCE-ROLES.json) · [Original pipeline](https://github.com/ForceField17/WatchDHL/tree/0c2acf16705d189007f140e2b210c2b900994892/WGS_data_preprocessing)

## Patient and breakpoint denominators

The published clinical cohort comprised eight patients with both FL and subsequent DHL. An additional FL time point was available for one patient. The public BEDPE contains two locus pairs for each of **nine** case labels. Its 18 coordinate pairs match all 18 rows of Supplementary Table 2 in both breakends, locus annotations and recurrence. In the eight cases used for Figure 1, all eight BCL2 rearrangements were shared across FL and DHL. Seven MYC rearrangements were reported only in DHL and one was shared. Counting every released row would instead give nine shared BCL2, two shared MYC and seven DHL-only MYC. [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC10703697.1/41588_2023_1561_MOESM3_ESM.xlsx) · [Author BEDPE](https://github.com/ForceField17/WatchDHL/blob/0c2acf16705d189007f140e2b210c2b900994892/BCL2_and_MYC_rearrangement/Circles/BCL2_MYC.bedpe)

The 18 pairs represent 36 breakends and 33 distinct genomic positions. All 36 sample–locus–position combinations appear in the separate 46-row plot map. The public Circos tables have a different scope, with 14 FL and 49 DHL rows distributed over seven and eleven case labels respectively. These counts should be interpreted as plot-input sizes. The attachment caption describes the four read supplements ambiguously. The actual worksheets are BCL2 FL (S6), MYC FL (S7), BCL2 DHL (S8) and MYC DHL (S9). Each has nine distinct breakpoint headers matching Table 2. [Count and coordinate audit](STUDY-PUBLISHED.json) · [Circos inputs](https://github.com/ForceField17/WatchDHL/tree/0c2acf16705d189007f140e2b210c2b900994892/All_SVs/CircosPlot)

## Allele fractions and Figure 1

The figure source defines the variant allele fraction as `2J / (2J + R_left + R_right)`, with junction-spanning read count `J` and separate reference-read counts on the two partners. The original study file has 55 rows, including controls and observations outside the plotted clinical cohort. The figure workbook has 19 measured observations per locus across nine labels. All 38 workbook rows match the author file in their three counts. The later FL sample is labelled FL.b in the workbook and B.FL in the plotting file. The earlier sample and non-tumor observations are excluded by the plotting code. The authors also exclude three case labels before plotting. [Released count table and original R](https://github.com/ForceField17/WatchDHL/tree/0c2acf16705d189007f140e2b210c2b900994892/BCL2_and_MYC_rearrangement/Allele_frequency) · [Figure source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10703697.1/41588_2023_1561_MOESM4_ESM.xlsx)

We counted 616 illustrated split reads across 39 labelled sections of S6–S9. The 38 sections corresponding to figure-workbook observations contain 556 reads, and all 38 counts equal the reported junction numerators, including zero-read sections. The additional FFPE section contains 60 reads and has no separate entry in the figure table. The supplements do not provide independent whole-locus read-depth measurements for recomputing both reference denominators from alignments. [Read-count verification](STUDY-PUBLISHED.json)

| Locus | Matched FL/DHL patients | Median FL AF | Median DHL AF | Patients with higher DHL AF | One-sided paired Wilcoxon P | Source figure label |
|---|---:|---:|---:|---:|---:|---:|
| BCL2 | 8 | 0.4432 | 0.7302 | 7 | 0.02734375 | 0.027 |
| MYC | 8 | 0 | 0.4602 | 8 | 0.00390625 | 0.0039 |

Executing the original ggpubr sample filtering and test expressions reproduced both printed PDF labels. Independent case-keyed R signed-rank tests gave the same values. The Java command reproduced unrounded AF calculations on all 55 author rows and all 38 workbook rows. The largest absolute differences versus stored rounded values were 3.69 × 10⁻⁸ and 4.48 × 10⁻¹⁰ respectively. The author table contains 19 observations with zero junction reads and positive total coverage. [Packaged evidence](STUDY-NATIVE.json) · [Original R check](../../../tools/literature/manta/study_figure.R)

## Coordinate review

The native BEDPE review preserves the repeated case identifiers and both original one-base intervals. All five target panels were executed on the unmodified author table. The original R plotting bounds include observed breakpoints and padding. Their complete coverage reflects how the plot was constructed. The gene spans and feature blocks give distinct answers to whether a breakpoint lies within a transcribed locus or a displayed exon feature. [Original plotting code and annotation](https://github.com/ForceField17/WatchDHL/tree/0c2acf16705d189007f140e2b210c2b900994892/BCL2_and_MYC_rearrangement) · [Independent Ensembl reference](STUDY-REFERENCES.json)

| Target definition | Target intervals | Selected author pairs | Endpoint–target matches |
|---|---:|---:|---:|
| Original BCL2 and MYC figure windows | 2 | 18/18 | 18 |
| Outer coordinates of the source transcript features | 2 | 11/18 | 11 |
| Individual source transcript feature blocks | 9 | 8/18 | 8 |
| Unique published one-base endpoints | 33 | 18/18 | 36 |
| Independently extracted Ensembl release 110 gene bodies | 2 | 11/18 | 11 |

Input BEDPE and target BED intervals use zero-based half-open overlap. The one-based closed Ensembl gene bounds were converted once when building their BED. The `exact-ends` panel checks representation and both-end handling using the same published endpoints. [Per-profile checks](STUDY-NATIVE.json)

**Original patient-level calling and IGV adjudication were skipped.** The authors' 599-entry public source tree has no VCF, BCF, BAM or CRAM. Raw WGS is under controlled dbGaP access. Repeating the clinical call-and-review workflow requires authorized patient alignments, applicable matched normals and original manual review records. The released count formula requires both reference-read operands; a Manta PR or SR field alone cannot supply them. [Study access](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003398.v1.p1) · [Source inventory](STUDY-SOURCES.json)

## Reproduction and recovery

Set `WORK` to a fresh private work directory and `JAR` to the qualified application. Run the following from `tools/literature/manta`. R needs ggpubr, and Python needs pypdf for verifying both published PDF labels. The checked historical-host replay used ggpubr 1.0.0. The original paper does not pin that package version.

```sh
python3 study_intake.py "$WORK"
python3 study_published.py "$WORK"
python3 study_references.py "$WORK"
python3 study_native.py "$WORK" --jar "$JAR" --run-name native
```

The two reusable reference objects have verified GCS generations and restore commands. The actual public participant files and scientific results stay in the private archive on the authorized host at `~/.local/share/omicsmatic/manta/study-v1/p089-manta-study.tar.gz`. The private inventory contains the complete member list. [Reference recovery](STUDY-REFERENCES.json) · [Private archive verification](STUDY-PRIVATE-RETENTION.json)
