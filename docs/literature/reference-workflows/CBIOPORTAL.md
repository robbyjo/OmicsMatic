# cBioPortal study comparisons

Five papers account for nine observations in the [paper catalog](../catalog-20261215/tool-uses.tsv). The commands use published clinical tables, case lists and molecular profiles from pinned [DataHub releases](https://github.com/cBioPortal/datahub). Run `java -jar omicsmatic.jar cbioportal --help` for the accepted options. Replace the example JAR name with your own build.

**Access and missing data** The public replay covers P056 polyps, P133 survival, P143 tumor subtypes, R018 MSK-MET cohort selection and R012 summary statistics. Skip the controlled GENIE release 15 colorectal analysis and individual MSK-IMPACT reconstruction without approved access. Supply your own permitted data for those analyses. A database browser session and author-side filters cannot be reconstructed from a citation alone.

## Native commands

- `retrieve` verifies a full Git revision and the DataHub payloads. Supply `--source-dir` for offline replay, preserving the hidden `.index` directory. Specify the needed profiles before selecting genes. Retain the source files and checksums with each analysis.
- `clinical-cohort` joins specimens to patients and applies declared clinical filters. Use `sample.` and `patient.` prefixes. A minimum mutation-row threshold counts MAF records. Distinct patients, specimens and variants are different quantities.
- `mutation-frequency` counts gene carriers among assayed specimens and patients. The denominator must include profiled specimens without a mutation in the target gene.
- `expression-survival` takes ordered assay preferences, index biopsies, gene, endpoint and cutpoint settings. Review the selected observations, Kaplan–Meier risk sets, log-rank result and Cox estimate together.

## Public data and independent checks

### P056 colorectal polyps

The [P056 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12804087/) [peer response on page 13](https://pmc-oa-opendata.s3.amazonaws.com/PMC12804087.1/41586_2025_9762_MOESM4_ESM.pdf#page=13) describes 7% CTNNB1 mutations. The referenced [HTAN cohort figure](https://pmc.ncbi.nlm.nih.gov/articles/PMC8941949/#F1) shows 10%. The [earlier](https://github.com/cBioPortal/datahub/tree/7d1c8d0962772850d5aa17afce2905d5d7b16b74/public/crc_hta11_htan_2021) and [later](https://github.com/cBioPortal/datahub/tree/f02402eb22402cd442e8b5f9aabde21d7fd87093/public/crc_hta11_htan_2021) releases each yielded 3 mutated polyps among 30 exome-profiled polyps (10%) and 3 carriers among 28 participants (10.7%). The gene panel matrix and sequenced case list agreed on all 30 samples. Restricting to T41A gives 2/30 (6.67%). This possible explanation for 7% remains unconfirmed. No additional mutation filter was inferred. The public polyp denominator cannot verify the separate GENIE comparison.

### P133 expression and survival

The authors used cBioPortal data for the [PTGES3 analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695660/#Fig16). The replay joins the [pinned prostate cancer release](https://github.com/cBioPortal/datahub/tree/eff4d744859d74bb49ca2a743d3dc711e75294cb/public/prad_su2c_2019) to the [first-line treatment workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC6561293.1/pnas.1902651116.sd01.xlsx).

The endpoint table specified index biopsies for 128 patients. Of these, 29 had no selected measurement. The comparison used the 25th percentile within each full assay, assigned ties to the low group and preferred capture when both assays were available. All 99 assignments (20 low, 79 high) and 95 risk sets matched the independent R analysis. The high versus low hazard ratio was 2.573 and the log-rank P value was 0.01151. The authors report 2.6 and 0.012. The study gives a download date. The replay uses the preceding repository revision, so a matched estimate alone cannot establish an identical historical portal export.

### P143 breast cancer subtypes

The [paper](https://doi.org/10.1038/s41588-024-01883-8) used cBioPortal for breast tumor labels and obtained separate data from the Genomic Data Commons. The [author deposit](https://zenodo.org/records/13886677) supplies labels for 972 tumors. The study does not identify a cBioPortal edition or handling of ambiguous receptor tests. The replay therefore compares three candidate studies at [one pinned revision](https://github.com/cBioPortal/datahub/tree/d5f07cdbc33a25089222f91c6ec07a972da783a4/public).

The comparison assigns ER+ for positive ER, triple-negative for three negative tests and ER− for negative ER with positive PR or HER2. Other combinations remain unknown. Each portal result is checked against the original clinical fields before applying this rule.

| Study | Exact sample matches | Classifiable tumors | Matching labels among classifiable tumors |
| --- | ---: | ---: | ---: |
| Firehose Legacy | 972 | 866 | 865 |
| Cell 2015 | 743 | 657 | 656 |
| Nature 2012 | 735 | 680 | 662 |

Do not interpret missing receptor results as negative. The original subtype rule remains unresolved even with the close Firehose agreement.

### R012 ancestry comparisons

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597819/) describes anonymized MSK-IMPACT data uploaded under Project GENIE. Only published aggregates were analyzed. The Python helper combines coefficients using the reported cohort fractions and calculates the variance from squared weighted standard errors. Benjamini–Hochberg adjustment uses the 272 reported ancestry, cancer and alteration combinations in Table 1 and 26 cancer strata in Table 3.

The [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597819.1/41588_2025_2371_MOESM3_ESM.xlsx) gave 396 significant results among 4,757 gene-level tests and 30 among 125 burden tests at FDR < 0.05. The largest absolute P difference for Table 3 was 0.0000362 with rounded inputs. This check does not involve native clinical retrieval or infer individual ancestry.

### R018 MSK-MET cohort preparation

The [study](https://doi.org/10.1038/s41588-026-02666-z) used MSK-MET from cBioPortal. The comparison covers only this cohort. It uses the [author archive](https://zenodo.org/records/20038793) to check clinical selection and the deposited fitted model. Applying the reported purity and minimum two mutation-record filters to 25,775 specimens gave the following results.

| DataHub release | Mutation rows | Eligible specimens |
| --- | ---: | ---: |
| [Publication-matched](https://github.com/cBioPortal/datahub/tree/407d7340aeee1bee00eeab729c9df411348cc424/public/msk_met_2021) | 230,419 | 21,989 |
| [Later snapshot](https://github.com/cBioPortal/datahub/tree/582e2862e963f6f13840625dfbdaa09e7dcca560/public/msk_met_2021) | 228,253 | 21,979 |

All 21,937 specimens in the fitted input belonged to the original 21,989 selected specimens. The 52 other selections were absent from that input. Inspect the archived membership before equating a preliminary clinical filter count with the paper's survival cohort. The checker reads the published model to identify its members and does not refit it.

## Reproduce the checks

Use Python 3.11 or later with openpyxl 3.1.5, Java 21 and R with survival. Keep outputs in a private directory. Only `comparison.json` is designed as an aggregate summary. No individual records or R objects are distributed here. File names below refer to the root of the local `inputs` directory. Only supply files for the selected papers.

| Paper | Required local files |
| --- | --- |
| P056 | `data_gene_panel_matrix.txt` from the [HTAN study folder](https://github.com/cBioPortal/datahub/tree/7d1c8d0962772850d5aa17afce2905d5d7b16b74/public/crc_hta11_htan_2021). Use the resolved file contents. |
| P133 | `pnas.1902651116.sd01.xlsx` from the first-line treatment link above |
| P143 | `mhc_hammer_scripts_data_zenodo.zip` from record 13886677 |
| R012 | `41588_2025_2371_MOESM3_ESM.xlsx` from the workbook link above |
| R018 | `data.zip` from record 20038793 plus `results/msk_met_INCOMMON.rds` extracted from its `results.zip`. Supply the original model only. |

For offline replay, also place the complete original retrieval `source` directory at `inputs/NAME/source` for each needed snapshot. Use `P056-earlier` and `P056-later` for the two HTAN releases, `P133` for the prostate study, `brca_tcga`, `brca_tcga_pub2015` and `brca_tcga_pub` for the three breast studies, and `R018-paper-pinned` and `R018-current` for the two MSK-MET releases. The latter name is a fixed comparison snapshot. The R012 helper needs only the workbook. This is the mode used for the package comparisons.

```sh
python tools/literature/reference_workflows/cbioportal_check.py --jar omicsmatic.jar --inputs inputs --out checks
```

Pass `--paper P133` to select one study, repeating the switch for more. Add `--online` to let the Java command fetch a pinned public study when its offline source folder is absent. The supplemental inputs above are still required. No portal login is used.

**SKIP3** means an input, permission or runtime was unavailable. Supply the listed files with verified checksums or install the missing dependencies where permitted. **FAIL2** means a calculation or source check failed. Correct the reported issue before rerunning in a fresh directory. Ignore partial outputs and inspect `WARNINGS.md` and `analysis-status.json` when present.
