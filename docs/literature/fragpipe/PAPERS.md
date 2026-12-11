# FragPipe in two human proteomics studies

## P133 · PTGES3 in prostate cancer

Li et al. used FragPipe’s default label-free quantification workflow to search human UniProt, including contaminants and decoys. MSFragger searched the spectra. PeptideProphet and ProteinProphet validated peptide and protein identifications at 1% FDR. The article does not specify the FragPipe or search-engine version. [Nature Genetics Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695660/) · [PRIDE PXD066297](https://www.ebi.ac.uk/pride/archive/projects/PXD066297)

**Search skipped.** Repeating the original search requires a separately licensed MSFragger installation and a valid copy of the authors’ search database. The deposited FASTA is a 4,568-byte ProteomeXchange metadata file about a different study. It contains zero FASTA headers. The original submission lists six Thermo RAW files, that database file and one combined protein report. Its file inventory contains no workflow file, search log or per-run identification report. The current PRIDE API lists nine files, adding the later community SDRF to the eight original objects. [Original submission](https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/submission.px_1) · [Deposited database](https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/2023-04-10-decoys-uniprot_hum_proteome.fasta) · [Eight-file inventory](../msfragger/PRIDE-FILES.json)

The released `combined_protein.tsv` has 3,857 protein groups, including 60 with indistinguishable accessions. For each of five measures, the independent verifier extracted 23,142 measurements, preserving the published text and source column order (`10, 11, 12, 7, 8, 9`). The packaged Java command reproduced all 115,710 measured cells and the original protein group annotations byte for byte. All 11,571 sums of the three kinds of per-experiment spectral counts equaled their published combined counts. Each intensity channel contains reported zeros. They remain zero when extracting the matrices. [Deposited protein report](https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/combined_protein.tsv) · [Reference results and output checksums](STUDY-RESULTS.json) · [Packaged Java comparison](MATRIX-QUALIFICATION.json)

| Measure | Protein groups | Experiments | Reported zero cells |
| --- | ---: | ---: | ---: |
| Intensity | 3,857 | 6 | 2,490 |
| MaxLFQ Intensity | 3,857 | 6 | 2,588 |
| Spectral Count | 3,857 | 6 | 4,606 |
| Unique Spectral Count | 3,857 | 6 | 5,094 |
| Total Spectral Count | 3,857 | 6 | 4,361 |

### Sample identities and Figure 3A

The original submission names six numbered RAW files. The authors’ figure workbook separately names three sgGAL4 control replicates and three sgPTGES3 knockdown replicates. A later **community-generated** SDRF (v1.1.0, `sdrf-agentic-annotator v0.1.0dev`) assigns runs 7–9 to controls 1–3 and runs 10–12 to knockdown replicates 1–3. The author and community records have separate provenance. The native matrix command preserves the original numbered labels. [Figure 3 source workbook](https://s3.amazonaws.com/pmc-oa-opendata/PMC12695660.1/41588_2025_2388_MOESM4_ESM.xlsx) · [Community SDRF](https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/PXD066297_community_annotated.sdrf.tsv)

An independent comparison tested all 720 assignments of the numbered runs to the six workbook columns. For each intensity measure it matched exact gene names occurring once in each source, required six positive reported intensities and nonconstant measurements, and correlated each protein group’s six log₂ intensities with its six published normalized values. Each group contributed equally to the mean Pearson correlation. The community assignment ranked first for both measures. The second-best assignment exchanged runs 11 and 12 in both comparisons. These correlations support the sample mapping. The authors’ normalization and differential-expression results remain a separate comparison. [Calculation and complete results](STUDY-RESULTS.json) · [Downstream MetaboAnalyst comparison](../metaboanalyst-proteomics/QUALIFICATION.json)

| Report measure | Eligible matched genes | Best mean correlation | Second-best mean correlation |
| --- | ---: | ---: | ---: |
| Intensity | 2,782 | 0.37530 | 0.33888 |
| MaxLFQ Intensity | 2,781 | 0.33026 | 0.30092 |

The normalized sheet contains 3,199 genes. The figure’s statistical table contains 3,198. PXN occurs only in the normalized sheet. The normalized sheet and the deposited report share 3,124 unambiguous exact gene labels. [Figure 3 source workbook](https://s3.amazonaws.com/pmc-oa-opendata/PMC12695660.1/41588_2025_2388_MOESM4_ESM.xlsx)

### The authors’ Zenodo normalization

The authors also released a 3,012-accession normalized table and a 3,008-row test-results table on Zenodo. Matching by exact accession and testing all 720 sample assignments again ranked the community mapping first for both intensity channels. Mean within-protein correlations were 0.40166 for Intensity (2,739 accessions) and 0.35542 for MaxLFQ (2,738 accessions). [Original Zenodo archive](https://zenodo.org/records/15678438) · [Comparison results](STUDY-ZENODO.json)

**The two author releases give different numerical results.** Of 17,748 paired normalized values for 2,958 unambiguously mapped genes, none matched the workbook within an absolute tolerance of 0.00001. The smallest absolute difference was 0.068315. None of the 2,974 p-values matched the figure table within a relative tolerance of 0.0001. Choose the source that corresponds to the analysis you are reporting. The authors’ R script takes pre-normalized data with named replicates as input. [Zenodo verifier](../../../tools/literature/fragpipe/study_zenodo.py) · [Authors’ R script](https://github.com/haolongli87/ptges3_resources/blob/3aeb503348e52b1f0b88d47839427380250c0ea5/masspec_post_process_sgPTGES3/scripts/01_prepare_data.R)

## P027 · CAAP1 immunoprecipitation

The Methods identify FragPipe GUI 18.0 as the software for orchestration and post-processing of the MSFragger search. Supplementary Table 4 reports control and 3×HA–CAAP1 counts for 2,041 distinct accessions. Counts were positive for 1,154 control proteins, 1,263 CAAP1 proteins and 771 proteins in both preparations. The control/CAAP1 counts were 0/76 for ZC3H14 (MSUT2), 3/39 for RTCB and 3/20 for AKAP17A. These results come from the authors’ table. The search engine version, historical database release and original search have not been verified. [Paper Methods](https://doi.org/10.1038/s41586-025-09853-8) · [Supplementary Table 4](https://s3.amazonaws.com/pmc-oa-opendata/PMC12779559.1/41586_2025_9853_MOESM6_ESM.xlsx)

## Reproduce the comparisons

Run from the repository root with Python 3 and openpyxl 3.1.5. The verifier checks full source checksums and both papers’ Methods paragraphs. The optional comparison reads each packaged output from a directory named for its measure.

```sh
python -B tools/literature/fragpipe/study.py public-inputs study-results.json --fetch
python -B tools/literature/fragpipe/study.py public-inputs compared-results.json --compare path/to/five-measure-directories
python -B tools/literature/fragpipe/study_zenodo.py public-inputs zenodo-results.json
```

The original report and both workbooks already have generation-specific GCS restore commands and checksums. Restore the original Zenodo archive before running the separate Zenodo comparison. The source verifier can also recover the eight small public inputs directly from their official hosts. [Generation-pinned study sources and restore commands](STUDY-REFERENCES.json) · [P133 reference restoration](../metaboanalyst-proteomics/REFERENCE-GCS.json) · [P027 reference restoration](../msfragger/REFERENCE-GCS.json) · [Verifier](../../../tools/literature/fragpipe/study.py)
