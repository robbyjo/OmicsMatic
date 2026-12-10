# TEMR in P177

Hou et al. introduced TEMR and applied it to blood biomarker and disease GWAS summary statistics. The application targeted East Asian, African and Hispanic/Latino populations using European data and the other available groups as auxiliary information. In the fixed corpus of 250 journal articles, only P177 contained a direct TEMR use. The paper links an R implementation and a separate simulation repository. The latter contains seven simulation scripts. Neither repository supplies the harmonized per-instrument application dataset or a clinical application script. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/) · [Full-corpus audit](SOURCE-ROLES.json) · [Original R package](https://github.com/hhoulei/TEMR/tree/6566f33527c6e575aaced2840518c1a11aaa2957) · [Author simulation scripts](https://github.com/hhoulei/TEMR_Simul/tree/b4cccda71ff1d2848184473cfdb2394e8d1dcbf9)

The Methods describe taking the union of exposure variants with P < 5 × 10⁻⁸ in any of four ancestry groups, ranking the variants with a combined P, then clumping at r² < 0.01 in the target ancestry. The paper calls the combination Fisher’s method, while its displayed formula adds inverse-normal transforms of two-sided P values. Reconstructing the final order requires resolving that convention. Table S8 gives the GWAS sources. The Methods cite S7 at this point, but the publisher’s S7 contains weak-instrument simulations. [Methods and results](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/) · [Publisher workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739928.1/mmc2.xlsx)

## Published application estimates

Recalculating odds ratios as exp(TEMR beta) reproduced all 17 odds ratios explicitly reported in the application results to two decimal places. For platelet count and type 2 diabetes, the East Asian coefficient of −0.380829647 gives OR 0.68, and the Hispanic/Latino coefficient of approximately −0.023406 gives OR 0.98. Table S9 reports 15 instruments for this pair. The workbook does not identify the instruments. [All 17 effect comparisons](STUDY-COMPARISON.json)

Table S9 has 79 distinct biomarker–disease pairs, spanning 16 exposures and five outcomes. Basophil count and type 2 diabetes is the absent pair in the 16-by-five grid. Exactly 19 pairs have at least one absolute cross-ancestry correlation above 0.6, as reported for Figure 6. Each row supplies six correlations. [Figure 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/#fig6) · [Source-table audit](STUDY-COMPARISON.json)

| Target | Deposited pairs | Distinct exposures | TEMR P < 0.05 | S10 nominal count | TEMR P < 0.05/80 | S10 corrected count |
|---|---:|---:|---:|---:|---:|---:|
| East Asian | 80 | 18 | 14 | 9 | 5 | 3 |
| African | 84 | 18 | 4 | 4 | 0 | 0 |
| Hispanic/Latino | 81 | 17 | 7 | 5 | 3 | 2 |

These counts use each numeric P value in S11–S13. S10 labels the thresholds with a greater-than sign. The paper uses the less-than thresholds shown above. Restricting the exposures to the 16 named in S9 gives three corrected East Asian associations. The Hispanic/Latino table includes a literal zero P for diastolic blood pressure and type 2 diabetes. The same row and both of the other corrected Hispanic/Latino associations have no numeric P for any of the seven comparator methods. Restricting to S9 exposure names and positive reported P values gives 3, 0 and 2 corrected associations. This sensitivity reproduces the headline totals, while preserving the complete deposited records and their missing comparisons. The paper does not document this particular filter. [Row-level accounting and alternative counts](STUDY-COMPARISON.json) · [Author counts in S10–S13](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739928.1/mmc2.xlsx)

## What the public ancestry labels establish

P177 Table S8 cites PAGE GWAS Catalog accessions for several Hispanic/Latino traits. The underlying studies report multiple ancestry groups. The first 1,844 complete records in the deposited platelet file all report N = 29,328. The first 1,623 complete records in the deposited type 2 diabetes file report N = 45,725. Both match the total GWAS Catalog discovery sample sizes. The corresponding Hispanic/Latino subgroup counts in the Catalog, 18,949 and 20,480, match P177 Table S8. MCHC and hypertension likewise have distinct total and subgroup counts in the official metadata. [Checked source rows, ancestry counts and checksums](STUDY-PAGE-SOURCES.json) · [Platelet study](https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST008039) · [Type 2 diabetes study](https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST008048)

**The published four-population TEMR fit could not be rerun exactly.** It requires the selected instrument IDs, aligned alleles and per-population exposure/outcome betas and SEs, the source-specific LD clumping configuration, the fit settings and the ancestry-specific source estimates actually used. The published P and beta comparisons above verify reported outputs. A user with the harmonized inputs can supply them to the packaged estimator. The two full PAGE summaries support a consortium-wide source check.

## Restore the study evidence

The reference manifest identifies the original publisher files, GWAS Catalog records and byte ranges. It provides the generation-pinned GCS restore command, member sizes and SHA-256 hashes. For a complete check of the supplementary estimates, run the following commands from the repository root after extracting the reference ZIP. [Reference manifest](STUDY-REFERENCES.json)

```sh
python3 tools/literature/temr/study_compare.py restored/mmc2.xlsx new-comparison.json
python3 tools/literature/temr/study_page_metadata.py restored new-source-check.json
```

## Genome-wide PAGE source check

Across all 30,743,395 original platelet records and 23,997,819 original type 2 diabetes records, the two releases report only the consortium-wide sample sizes of 29,328 and 45,725 respectively. There were 966 distinct GRCh37 platelet variants with P < 5 × 10⁻⁸ and finite beta and SE. Of these, 964 had a unique diabetes estimate at exactly the same chromosome, position and allele pair. The receipt records allele orientation, original sample counts and a descriptive example selected by exposure P on each chromosome. This crosswalk verifies the source GWAS data. Estimating the published 15-instrument effect in Hispanic/Latino participants would additionally require their ancestry-specific inputs and instrument IDs. [Genome-wide source comparison](STUDY-PAGE-COMPARISON.json) · [Exact extracted source rows and restore instructions](STUDY-PAGE-REFERENCES.json)

To repeat the genome-wide scan from the original public archive files, use a new working directory. The downloader retains range checkpoints until validation finishes.

```sh
python3 /path/to/OmicsMatic/tools/literature/temr/study_page_fetch.py page
python3 /path/to/OmicsMatic/tools/literature/temr/study_page_check.py page STUDY-PAGE-COMPARISON.json
```
