# Software used alongside DeepRVAT

The RareEffect study used LOFTEE to define variant groups and the PheWAS R package to define diseases. The original DeepRVAT study used PyTorch and Lightning to train its models, the `bgen` package to write their scores as pseudovariants, and R’s `stats` functions to fit phenotype predictions. The tables give each component’s reported role. Paragraph numbers refer to the frozen JATS corpus. The source record includes hashes, supplementary file locations and the three targeted cross-paper name checks. [Source anchors and complete roles](STUDY-METHODS.json) · [Study result verification](STUDIES.md)

## P141 · RareEffect

| Component | What the authors did | Source |
|---|---|---|
| RareEffect, SAIGE and SAIGE-GENE+ | Estimated rare-variant effects, fitted the null mixed model, and selected genes for rare-variant scores. SAIGE-GENE+ provided the combined SKAT-O significance statistic used by the comparators. | ¶11, 36, 54–58 and Supplementary Note 2 |
| FaST-LMM algorithm | Used its variance-component optimization in RareEffect. A separate run of the FaST-LMM software is unspecified. | ¶37, 39–40 |
| PRS-CS and SBayesRC | Estimated common-variant PRS weights. SBayesRC supplied the common-variant baseline for the DeepRVAT comparison. | ¶55 and Supplementary Table 5 |
| DeepRVAT | Averaged gene impairment from 30 pretrained models and estimated gene-level weights for a rare-variant PRS. | ¶58 and Supplementary Note 2, p. 4 |
| AlphaMissense and PrimateAI-3D | Used existing annotation scores as weights for gene burdens. Variants without available scores were excluded. | ¶58 and Supplementary Note 2, p. 4 |
| LOFTEE | Generated gene group files using the LoF transcript effect estimator. High-confidence loss-of-function calls entered the LoF class, and low-confidence calls entered the missense class. | ¶59 |
| PheWAS R package | Mapped ICD-10 codes to phecodes to define binary disease phenotypes. The package edition is unspecified. | ¶60 |

The catalog groups SBayesRC under its SBayesR family. The P141 observation names SBayesRC as the method used. The reporting summary also identifies SAIGE, SAIGE-GENE+ and RareEffect and links their common software repository. [P141 article](https://www.nature.com/articles/s41588-026-02705-9) · [Reporting summary, p. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/41588_2026_2705_MOESM2_ESM.pdf) · [Supplementary Note 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/41588_2026_2705_MOESM1_ESM.pdf)

## P154 · Original model and association testing

| Component or source | What the authors did | Source |
|---|---|---|
| DeepRVAT 1.0, PyTorch 1.13.1 and PyTorch-Lightning 1.5.10 | Implemented and trained DeepRVAT’s neural networks and computed ensemble gene scores. The reporting summary identifies Python 3.8. | ¶30, 36, 59 and reporting summary, p. 1 |
| `bgen` 1.6.1 | Wrote the samples-by-genes score matrix as BGEN pseudovariants for single-marker testing. The expected dosage is twice the impairment score. | ¶38 |
| SEAK 0.4.3 | Used the score test for burden and SKAT analyses and the kernel comparator from Monti et al. Also tested the resulting DeepRVAT scores. | ¶39, 41, 60, 62 |
| STAAR 0.9.6 | Tested five variant groups with PHRED-scaled annotations. | ¶40 |
| REGENIE 3.4.1 and PLINK 1.9 | Used REGENIE for association testing and a burden/SKAT comparator. Used PLINK to clump GWAS summary statistics for conditional testing. The reporting summary shortens the REGENIE release to 3.4. | ¶42, 60, 62 |
| BCFtools 1.10.2 and SAMtools 1.9 | Preprocessed UK Biobank exomes. The article gives BCFtools QC filters. The reporting summary names SAMtools alongside it without identifying a subcommand. | ¶46 and reporting summary, p. 1 |
| HDF5 1.10.6, GENCODE 38, gnomAD 3.0 and the Polygenic Score Catalog | Used a custom sparse HDF5 representation, assigned variants to protein-coding genes using exon boundaries, used allele frequencies, and imported common-variant PRS weights. | ¶47, 49, 51, 64 |
| Ensembl VEP 109 | Annotated consequence classes. Table S3 lists VEP as the source for CADD, Condel, SIFT, PolyPhen-2 and original PrimateAI scores. No separate execution of those predictors is established. | ¶39–40, 50, 56, 66 and Table S3 |
| DeepSEA and kipoi-veff2 | Obtained 919 DeepSEA predictions via kipoi-veff2 and retained six principal components. | ¶52, reporting summary, p. 1 and Table S3, rows 4–9 |
| DeepRiPe | Used the original developers’ code to predict effects on binding for six RNA-binding proteins. | ¶55 and reporting summary, p. 1 |
| SpliceAI, AbSplice DNA and AlphaMissense | Reduced four supplied SpliceAI delta scores to their maximum, took the maximum AbSplice score across tissues, and used precomputed AlphaMissense scores. Table S3 lists VEP 109 for SpliceAI, while the reporting summary excludes SpliceAI from its VEP statement. The exact delivery route is unresolved. | ¶50, 53–54 and Table S3, rows 16–18 |
| R 4.2.0 and `stats` | Fitted linear models with `lm` and logistic models with `glm` and `binomial()`. The paper gives the R edition only. | ¶71 |

[Read P154](https://www.nature.com/articles/s41588-024-01919-z) · [Reporting summary, p. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM2_ESM.pdf) · [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM4_ESM.xlsx)

## Three targeted checks across 250 papers

| Package | Confirmed paper uses | Ambiguities resolved |
|---|---|---|
| PheWAS R | P090 ¶41, P141 ¶60, P147 ¶26 and P235 ¶14 | P090 ran PheWAS v.2018-03-12 in R 4.0.3. P147 reports PheCode Map 1.2, which is the mapping release. Many papers use “PheWAS” for an analysis design or previously published results. |
| `bgen` writer | P154 ¶38 | P106 ¶44, P136 ¶31 and P191 ¶16 describe BGEN genotype files without identifying the writer. |
| LOFTEE | P023 ¶76, P106 ¶45, P141 ¶59, P142 ¶34, P159 ¶35, P194 ¶10, P204 ¶33, P210 ¶18 and P220 ¶14 | Searching for the expanded name retrieves P141. The component’s acronym is absent from that paragraph. |

The census covers frozen section paragraphs and 528 separately addressable list items. The latter provide additional LOFTEE evidence in P194, P210 and P220. Separately verified supplements establish SAMtools and kipoi-veff2 in P154. Run the audit with Python, pypdf, the frozen XML cache, and the corresponding `papers.json`. It verifies the study PDFs and the annotation workbook by SHA-256 in memory. [Audit script](../../../tools/literature/deeprvat/study_methods.py)

Restore both reporting-summary PDFs with the exact generation commands in the [GCS reference receipt](STUDY-METHODS-REFERENCES.json). The [archival script](../../../tools/literature/deeprvat/study_report_references.py) verifies every restored byte against the original publication. The P141 methods note and P154 workbook have separate restoration receipts. [P141 Supplementary Note 2](P141-REFERENCE-GCS.json) · [P154 Supplementary Table 3](STUDIES-REFERENCES.json)
