# Bionano Solve and Access in two human studies

**Original study execution was skipped.** Neither paper supplies an identified public set of matching molecule files, consensus maps, alignments and structural-variant call files. The published study evidence supports the assay counts, selected chromosome observations and review settings below. Running the original analyses requires authorized source data, matching references and control databases, and the applicable Solve and Access installations. [P082 methods](https://doi.org/10.1038/s41588-024-01999-x) · [P225 methods and supplement](https://doi.org/10.1016/j.ajhg.2024.07.002)

## P082 complex-karyotype AML

Bionano Solve 3.7 called somatic structural variants by aligning molecules to GRCh38 without a ploidy assumption, grouping molecules supporting a shared variant into consensus maps, and realigning the maps. Fractional somatic copy-number analysis used normalized label coverage, segmentation, a modal coverage baseline and masking of high-variance regions. The paper lists Access 1.7.1 under code availability. It leaves the specific Access analysis and filters unspecified. The study identifies EGA accessions for Strand-seq and CITE-seq and ArrayExpress for bulk RNA-seq. Its public code repository contains 80 files and no BNX, CMAP, XMAP or SMAP file. [Paper](https://doi.org/10.1038/s41588-024-01999-x) · [Authors’ code at the inspected revision](https://github.com/amleppa/scNOVA-CITE_paper/tree/34dba322b1be72b40ca4c0e76fe31fada5668f66)

| Public source | Independently checked observation |
| --- | --- |
| Supplementary Table 1, Assays | Of 16 named specimen entries, 15 have a Strand-seq mark and three have an optical genome mapping mark. These are primary salvage material from HIAML85 and patient-derived xenografts PDX-CK282 and PDX-CK397. Primary CK282 and CK397 have separate rows. |
| Supplementary Table 3 | For HIAML85, 66 chromosome 3 Strand-seq inversion rows from 66 cells share the interval 128,600,000–169,000,000. For CK397, 70 cells contribute 139 inversion rows and one deletion row. Two inversion intervals account for 70 and 69 rows, respectively. |
| Supplementary Table 4 | The 15 unique CK282 segment pairs each have a reported denominator of 76 cells. Nine correlations are positive and six negative. Adjusted p-values range from 3.40 × 10⁻¹⁹ to 0.00277. These are scTRIP co-segregation footprints from Strand-seq, the origin of the paper’s 15 high-confidence translocations. |
| Fig. 1 and Supplementary Fig. 3 | The paper reports that optical genome mapping confirmed the chromosome 3 rearrangements in HIAML85 and CK397 and identified 11 intrachromosomal fusions across CK397 chromosome 3q. The published consensus-map illustration in Supplementary Fig. 3b shows a selected CK397 rearrangement. The workbook does not supply the 11 optical call records. |

The two inversion intervals in CK397’s per-cell table and the 11 reported optical fusions count different types of observations from different specimens and assays. Describing those totals as optical call concordance would require matching optical calls and breakpoints. [Released workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-024-01999-x/MediaObjects/41588_2024_1999_MOESM4_ESM.xlsx) · [Original supplementary figure](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-024-01999-x/MediaObjects/41588_2024_1999_MOESM1_ESM.pdf) · [Checked counts and source intervals](STUDY-RESULTS.json)

## P225 chromosome 15q duplication

Document S1, physical PDF page 15, reports a Saphyr target of 1,500 Gbp or 400× effective GRCh38 coverage for the Solve 3.6.1 rare-variant workflow. The second workflow downsampled to 400 Gbp or 100× coverage, assembled haplotype consensus maps de novo and aligned them to GRCh38. Both workflows used reference coverage for copy-number calls. These are reported targets. The public figure provides no measured sample-level coverage totals. [Original supplementary methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/mmc1.pdf#page=15)

Access 1.6.1 supported human review of structural and copy-number calls. The authors applied Bionano masks for difficult GRCh38 regions, retained variants present in strictly less than 1% of the healthy control database, applied the confidence settings below and manually curated the survivors. The supplement leaves the score-boundary equality rule and mask database revision unspecified.

| Variant class as printed | Reported confidence value |
| --- | ---: |
| Indels | 0 |
| Inversions | 0.7 |
| Intrachromosomal fusions | 0.3 |
| Intrachromosomal translocations | 0.65 |
| Duplications | −1, an unscored placeholder |

The supplement uses “intrachromosomal” for both the fusion and translocation entries. Assigning the 0.65 threshold to an interchromosomal SMAP event would require further evidence. The strict frequency comparison also requires knowing whether a supplied table stores a proportion or a percentage. [Original review criteria](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/mmc1.pdf#page=15)

Figure S1a lists six affected samples with prior validation. Its caption identifies tetrasomy of the Prader–Willi/Angelman critical region in all six. Panel b shows additional optical copy-number evidence for AN05983 and AN06365. The two ideograms show copy-number changes and leave chromosomal structure unresolved. They do not report numeric breakpoints or individual calls. Data S1 contains 11 scientific files comprising differential expression, accessibility and motif results, with no optical-map file. The article identifies dbGaP and SFARI for access to its human sequencing data. [Figure S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/mmc1.pdf#page=2) · [Data S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/mmc2.zip) · [Study evidence](STUDY-RESULTS.json)

## Availability of normalization controls

The HGSVC2 population release lists 33 DLE-1 raw molecule files. Its companion Solve 3.5 release lists 33 assembly CMAPs, 99 SMAPs and 99 VCFs. The README identifies each CMAP as an assembled contig map. Building a molecule-depth control panel from the BNXs requires a matching molecule-to-reference alignment and per-label coverage calculation. These releases do not provide the original P082 control profiles. [Raw molecule manifest](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC2/working/20200117_Bionano_optical_maps/20200213_bionano_HGSVC2_manifest.txt) · [Assembly README](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC2/working/20200219_Bionano_optical_map_SVs/20200219_assemblies_and_SVs_README.txt) · [Assembly manifest](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC2/working/20200219_Bionano_optical_map_SVs/20200219_assemblies_and_SVs_manifest.txt)

The public OMKar ENA project contained 108 analysis records at review. Their titles do not establish a normal-control subgroup. Bionano lists a GM24385 control sample for training and demonstration behind a download form. Neither source establishes the membership or per-label depths of the control cohorts used in the two papers. Validation with a separately identified technical panel must report its own sample composition. [OMKar ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJEB90248) · [Bionano public datasets](https://bionano.com/public-datasets/)

## Repeat the checks

Restore the eight public source objects to an empty directory with the generation-specific `restore` commands. Four sources reuse the existing Arriba and inferCNV reference generations. The independent reader uses Python and PyMuPDF 1.26.7. It verifies every input SHA-256 and checks the Open XML table cells, published caption text, embedded images and archival file lists. The identifiers read visually from Figure S1 are labeled as such in the verifier. Use a fresh output path. [Source checksums](STUDY-INPUTS.json) · [Generation-specific restore commands](STUDY-REFERENCES.json) · [Verifier](../../../tools/literature/bionano-optical-mapping/study_evidence.py)

```sh
python tools/literature/bionano-optical-mapping/study_evidence.py raw \
  --inputs docs/literature/bionano-optical-mapping/STUDY-INPUTS.json \
  --out independent-study-results.json
```
