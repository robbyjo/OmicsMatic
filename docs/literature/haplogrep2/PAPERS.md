# HaploGrep in the reviewed studies

## Southern Africa (P045)

The reporting summary names HaploGrep 2.1.16 and the 18 February 2016 edition of PhyloTree Build 17. Supplementary Data File 1 reports 28 haplogroups. The supplementary methods specify damage-repaired libraries when available, with an exception for Houdenbek. None of the six publicly indexed BAMs in the paper's ENA project represents that exception. [Article](https://doi.org/10.1038/s41586-025-09811-4) · [Source evidence and supplemental pages](SOURCE-ROLES.json)

For all six indexed samples, we extracted mitochondrial reads tagged with the damage-repaired read group, using the deposited whole-genome alignments and checksum-verified BAM indexes. We used a 75% base-agreement threshold and compared two consensus settings. The first used minimum mapping/base quality 30 and depth 3. The second used minimum mapping/base quality 20 and depth 1. These are independent reconstruction settings. The paper supplies no complete mitochondrial consensus recipe. HaploGrep 2.1.16 reproduced **6 of 6** published labels in both analyses. The packaged and direct software reports were byte-identical. The six comparisons cover the deposited runs with indexed alignments. [Results](STUDY-COMPARISON.json) · [Run accessions and input checksums](STUDY-SOURCES.json)

## Shimao (P071)

The authors identify HaploGrep2 and PhyloTree Build 17. Supplementary Table 1 contains 207 sample IDs and 206 haplogroup labels. We recovered all 33 GenBase mitochondrial sequences from the newer project and 172 assemblies from the earlier Genome Warehouse project cited by the paper. The comparison uses literal labels, preserving back-mutations and punctuation. [Article](https://doi.org/10.1038/s41586-025-09799-x) · [Earlier study and specimen crosswalk](https://doi.org/10.3389/fgene.2022.909267) · [Archived worksheets](STUDY-WORKBOOK-REFERENCES.json)

The 33 GenBase isolate names matched the study's kinship labels. For the earlier sequences, 167 matched through specimen IDs and four through specimen IDs plus excavation records. A fifth old accession could correspond to either of two published records for a tomb owner. We kept that ambiguity, leaving three current study rows without a unique deposited sequence. All 204 unambiguously linked rows had a published haplogroup.

| Release, original Build 17 | Newer GenBase records | Earlier Genome Warehouse records | Total exact published calls |
| --- | ---: | ---: | ---: |
| 2.1.16 | 27 / 33 | 157 / 171 | 184 / 204 |
| 2.1.25 | 27 / 33 | 157 / 171 | 184 / 204 |
| 2.4.0 | 28 / 33 | 157 / 171 | 185 / 204 |

Every direct software report matched its packaged counterpart byte-for-byte. The source paper leaves its patch version unspecified. The differences from published labels remain in the comparison alongside their counts. On the earlier paper's own 172-row table, all three releases reproduced 162 literal labels. [Numerical comparisons and differing labels](STUDY-COMPARISON.json) · [Sequence accessions and checksums](STUDY-SOURCES.json)

## Armenia (P180)

The study uses HaploGrep2 for maternal lineages. Supplementary Table S1 contains 34 newly sequenced individuals and two previously published comparator genomes. The two full public Figshare VCFs contained 433,261 and 855,508 loci, and the full Illumina BIM contained 713,014 loci. None of those three files had mitochondrial loci. The original sequencing reads are deposited separately under PRJEB78867. [Article](https://doi.org/10.1016/j.ajhg.2024.10.022) · [Complete Figshare coordinate audit](ARMENIAN-DEPOSIT.json)

The original Simons Genome Diversity Project archive contains mitochondrial alignments for both previously published comparator genomes. We linked them by the authors' sample IDs and compared two consensus settings. All three HaploGrep releases reproduced both published haplogroups under both settings, with byte-identical direct and packaged reports. The 34 newly sequenced genomes have raw FASTQ deposits and were outside this alignment-based comparison. [Comparator analysis and recovery instructions](ARMENIAN-STUDY.md) · [Numerical results](ARMENIAN-STUDY.json)

## Other catalog uses

P041 identifies HaploGrep2 in Supplementary Note 7. Its individual sequence inputs are governed by the National Centre for Indigenous Genomics. The comparison records the reported method. P002 is included as a bibliographic software attribution. [P041 article](https://doi.org/10.1038/s41586-023-06831-w) · [Reviewed source roles](SOURCE-ROLES.json)

## Reproducing the public comparisons

Restore the original P045, P071 and Xue study workbooks using the worksheet manifest. In a working directory, name the current study workbooks `P045.xlsx` and `P071.xlsx`, and the earlier workbook `DataSheet2.xls`. Use Python 3.11 or later, openpyxl 3.1.5, xlrd 2.0.2, curl and SAMtools 1.19.2. The Linux FASTA runs require a supported JVM and the three original HaploGrep JARs, arranged as `<engine-directory>/<version>/haplogrep.jar`. Run from the repository root with a new work directory for the comparison. [Input manifest](STUDY-WORKBOOK-REFERENCES.json) · [Runtime manifest](REFERENCES.json)

```sh
python3 tools/literature/haplogrep2/shimao_sources.py --out study/recovered
python3 tools/literature/haplogrep2/southern_sources.py --out study/p045-recovered
python3 tools/literature/haplogrep2/study_compare.py --root study --jar omicsmatic.jar \
  --engines /path/to/haplogrep2 --work study/comparison --report study/results.json
```
