# CIBERSORTx in two human studies

Public data support checks of the cortex study's reference profiles, bulk RNA input and 112 printed cell fractions, and the colorectal study's 5,324 plotted immune abundance values. The licensed B-mode analyses were skipped at the user's request. Neither article identifies a CIBERSORTx executable build. [Study comparison](STUDY-COMPARISON.json) · [Original source recovery](STUDY-REFERENCES.json) · [Command guide](README.md)

## P046 · Developing human cortex

The authors quantified sorted vRG, oRG, OPC and microglial bulk libraries with RSEM, imported the counts with `tximport`, and ran relative CIBERSORTx with B-mode correction and 100 permutations. The Methods describe combining neuronal and IPC subclusters to obtain eight reference classes. Extended Data Fig. 1h labels eight columns, including astrocytes (AC). The corresponding Methods list includes inhibitory neurons (iN). The released workflow repository and supplements do not supply the historical mapping or trained signature matrix. [Article and Extended Data Fig. 1h](https://doi.org/10.1038/s41586-026-10987-6) · [Study repository at the reviewed revision](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/tree/353b9a93ec420b20c7cf2e2f3949e36759a3af04)

The original UCSC reference contains 56,865 gene rows and 4,261 single-cell TPM profiles. Each reconstruction uses exact label matches for five glial classes, combines `EN-` and `nEN-` labels as EN, and takes the `IPC-` labels as IPC. Under the Methods interpretation, `IN-` and `nIN` contribute 985 iN cells, yielding 3,125 cells. Under the figure interpretation, 46 astrocytes yield 2,186 cells. Unmapped classes stay excluded, including MGE-IPC and dividing radial-glia labels whose historical assignments are undisclosed. Source-order verification covers all retained expression values, all cell assignments and both eight-class headers. The two selections overlap. [UCSC source matrix](https://cells.ucsc.edu/cortex-dev/exprMatrix.tsv.gz) · [Original cluster metadata](https://cells.ucsc.edu/cortex-dev/meta.tsv)

All fourteen released 4DN gene-expression TSVs passed their full official MD5 checks. Each contains the same 59,526 ordered genes. Gene-level RSEM import with `tximport` 1.26.1 reproduced every one of the 833,364 expected counts and 833,364 TPM values extracted independently from those originals. This check used `txIn=FALSE`, `txOut=FALSE` and `countsFromAbundance="no"`. The paper does not specify the importer version or override these settings. The NeMO release also identifies fourteen RSEM files. Anonymous file requests through the portal required authentication, while the official GA4GH DRS records supplied public 4DN Open Data URLs. [Study RNA-seq experiments](https://data.4dnucleome.org/browse/?type=ExperimentSetReplicate&dataset_label=RNA-seq+on+fetal+cortical+glial+cells) · [Example public DRS record](https://data.4dnucleome.org/ga4gh/drs/v1/objects/4DNFIH5P3KS6) · [NeMO archive](https://assets.nemoarchive.org/dat-poyuhj7) · [Pinned tximport source](https://github.com/bioc/tximport/tree/b665ba9824ba7932e65c3113d67b975bee4206b3)

Image decoding and an independent visual transcription agreed on all 14 × 8 printed fractions. The group bar identifies three MG, three OPC, four oRG and four vRG rows. Their displayed sums range from 0.99 to 1.01. Group summaries use those rounded inputs and keep their sums. The deposited RNA populations have the same four group sizes. The heatmap does not give an unambiguous accession for each displayed row. [Extended Data Fig. 1h](https://doi.org/10.1038/s41586-026-10987-6) · [Numerical comparison](STUDY-COMPARISON.json)

The bulk and single-cell releases require a gene-ID crosswalk for a joint analysis. Of the 59,526 bulk IDs, 58,780 begin with `ENSG`, 649 contain only digits and 97 are spike-in controls. Every one of the 56,865 UCSC row identifiers contains two identical symbol strings, as in `DDC8|DDC8`. Neither side contains an Ensembl gene ID. The full UCSC IDs, their prefixes and their suffixes each give zero exact matches to the bulk axis. Removing Ensembl gene version numbers gives zero matches and creates zero ambiguous bulk stems. The available materials do not establish the authors’ historical gene-ID mapping. [4DN study files](https://data.4dnucleome.org/browse/?type=ExperimentSetReplicate&dataset_label=RNA-seq+on+fetal+cortical+glial+cells) · [Single-cell reference](https://cells.ucsc.edu/cortex-dev/exprMatrix.tsv.gz)

## P148 · Human colorectal tumor immune composition

The authors used the LM22 signature to estimate 22 immune populations from gene expression annotated with GENCODE v43lift37. They specify B-mode correction, disabled quantile normalization and an exclusive mixture-fit cutoff of `P < 0.05`. Access to the raw human sequencing data is controlled. Figure 7a supplies both absolute and relative profiles. The four published groups contain 58, 22, 27 and 14 displayed stacks for each measure. Supplementary Table 23 gives multivariable model results with fourteen numeric entries and two explicit empty selections. Neither release provides the per-mixture fit P needed to replay the exclusion step. [Article and Fig. 7a](https://doi.org/10.1038/s41588-026-02692-x) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553305.1/41588_2026_2692_MOESM4_ESM.xlsx)

Each of the two sets of 121 × 22 bars was recovered from the original PDF vector geometry using its own printed scale. The absolute stacks, normalized within each displayed tumor solely for this cross-check, agree with the separately drawn ratio stacks to a maximum absolute difference of 0.00286 and a median difference of 0.000379. Directly calibrated relative totals span 1.00247–1.00317. The packaged summaries retain this display error. The figure supplies no tumor identifiers for connecting bar order to other study files. [Numerical comparison](STUDY-COMPARISON.json)

Three adjacent boxplots contain 128 filled markers for plasma cells, 128 for resting mast cells and 127 for resting NK cells. These marker counts differ from the stacked panel. The independently recovered boxplot points support the reported directions for all five focal comparisons. The caption specifies one-sided Wilcoxon tests. Reconstructed one-sided P-values are about half the printed P-values. The two-sided sensitivity check closely matches the published numbers. The comparison records the P and BH q for each test, grouped by cell type across six group pairs. The original rank-test script, patient-level fractions and correction family were unavailable, so the discrepancy's cause remains unresolved. The source figure marks `q < 0.1`. [Article text and Fig. 7a](https://doi.org/10.1038/s41588-026-02692-x) · [All five comparisons](STUDY-COMPARISON.json)

| Cell type and comparison | Published P | Reconstructed one-sided P | Reconstructed two-sided P |
| --- | ---: | ---: | ---: |
| Plasma, 3 higher than 1 | 0.011 | 0.00525 | 0.01051 |
| Plasma, 3 higher than 2 | 0.0012 | 0.000612 | 0.001223 |
| Plasma, 3 higher than 4 | 0.029 | 0.01429 | 0.02857 |
| Resting mast, 3 higher than 2 | 0.012 | 0.00607 | 0.01213 |
| Resting NK, 3 lower than 2 | 0.016 | 0.00789 | 0.01579 |

All five two-sided P-values round to the published precision. Four of five BH values do likewise. Resting mast gives 0.073 versus the printed 0.074. Base R 4.6.2 independently matched all 108 W, P and q values under the declared rule of exact tests for small untied samples and a continuity-corrected normal approximation otherwise. The receipt also retains R 4.6.2's different default for small tied samples. [Complete numerical results](STUDY-COMPARISON.json)

## Reproduce the public comparisons

Restore the reusable references and original DRS files using the generation and checksum records. Run these commands from the checkout on an authorized analysis host. The selected directory holds figure-derived observations, original bulk tables and the formatted reference as private research products. Python uses PyMuPDF 1.25.5, NumPy, Pillow and openpyxl. The rank check uses base R. Make tximport 1.26.1 available to the selected Rscript for the independent import check. [Reference recovery](STUDY-REFERENCES.json)

```sh
mkdir -p "$STUDY_DIR/work"
S=tools/literature/cibersortx
python3 "$S/study_cortex.py" "$STUDY_DIR/refs/P046-paper.pdf" \
  "$STUDY_DIR/refs/P046-exprMatrix.tsv.gz" "$STUDY_DIR/refs/P046-meta.tsv" "$STUDY_DIR/work/cortex-final"
python3 "$S/study_immune.py" "$STUDY_DIR/refs/P148-paper.pdf" \
  "$STUDY_DIR/refs/P148-tables.xlsx" "$STUDY_DIR/work/immune-with-markers"
python3 "$S/study_bulk.py" "$STUDY_DIR/refs/4dn" "$STUDY_DIR/work/bulk-final" --rscript Rscript
python3 "$S/study_compare.py" "$STUDY_DIR" "$OMICS_JAR" "$STUDY_DIR/work/qualification-final"
python3 "$S/study_ranks.py" "$STUDY_DIR" "$OMICS_JAR" \
  "$STUDY_DIR/work/qualification-final" "$STUDY_DIR/work/ranks-final"
```
