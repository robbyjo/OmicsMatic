# Published isoTWAS discoveries in adult and developmental cortex

The Java workflow selected **all 3,173 associations listed** in the authors’ supplementary discovery tables. S6 lists 3,043 adult transcript–trait associations across 14 traits. S8 lists 130 developmental associations across ADHD and Alzheimer’s disease. We matched each row by tissue, trait, gene and transcript. [Published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10703692.1/41588_2023_1560_MOESM4_ESM.xlsx) · [Supplementary legends, p. 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC10703692.1/41588_2023_1560_MOESM1_ESM.pdf#page=15) · [Full comparison by trait](SELECTED-TABLES.json)

| From 15 traits per tissue | Adult cortex | Developmental cortex |
|---|---:|---:|
| Transcript–trait associations passing all three statistical tests | 3,437 | 5,377 |
| Gene–trait associations with a passing transcript | 2,596 | 4,062 |
| Transcript–trait associations after the authors’ worksheet-export rule | 3,436 | 5,377 |
| Gene–trait associations after that rule | 2,595 | 4,062 |
| Entries present in the published selected worksheet | 3,043 | 130 |
| Published entries recovered by the Java workflow | 3,043 | 130 |

### Why the adult count changes by one

The authors’ code writes a trait worksheet only when at least two transcript rows pass. Exactly one transcript passed for adult panic disorder. Excluding that worksheet gives 2,595 adult gene–trait associations, matching the paper’s reported adult count. The developmental gene–trait count stays at 4,062, also matching the paper. The Java `P108.Selected` column preserves the statistical decision for each transcript, including the adult panic-disorder transcript. Apply the export rule when comparing worksheet totals. [Adult analysis script](https://github.com/bhattacharya-a-bt/isotwas_manu_scripts/blob/c0e9da9da1ac5a26ccccfd5839245c8ab05e2e8c/Real%20Data/Association%20Testing/ScreenConfirm_Adult.R) · [Developmental export](https://github.com/bhattacharya-a-bt/isotwas_manu_scripts/blob/c0e9da9da1ac5a26ccccfd5839245c8ab05e2e8c/Real%20Data/Association%20Testing/ScreenConfirm_Developmental.R#L207-L237) · [Study](https://doi.org/10.1038/s41588-023-01560-2)

### What the supplementary worksheets establish

For every listed row, confirmation P agreed with the publication to relative tolerance 10⁻¹⁰, and the supplied permutation P agreed exactly after numeric parsing. Screening-adjusted P differed from the published number on every listed row at that tolerance. The largest absolute differences were 2.09 × 10⁻⁵ in adult cortex and 6.28 × 10⁻⁶ in developmental cortex. All listed rows still passed. The native and original R workflows agreed with one another on every screening and confirmation decision when they used the same released raw inputs. The remaining numerical differences against the selected worksheets are unresolved. [Original software comparison](STAGEWISE-COMPARISON.json) · [Worksheet statistics](SELECTED-TABLES.json)

S6 and S8 include fine-mapping fields. Both legends describe a 15-trait analysis, but the deposited S8 ends at row 131 and contains only two traits. Neither selected worksheet has hidden rows or an Excel autofilter. The available study code reads the exported trait worksheets for fine mapping. The authors’ supplemental material does not explain the remaining differences in worksheet coverage. An absent worksheet row alone cannot establish that an association failed the statistical tests. [Published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10703692.1/41588_2023_1560_MOESM4_ESM.xlsx) · [Fine-mapping script](https://github.com/bhattacharya-a-bt/isotwas_manu_scripts/blob/c0e9da9da1ac5a26ccccfd5839245c8ab05e2e8c/Real%20Data/Association%20Testing/FineMapping_Developmental.R#L14-L29)

**The cross-tissue totals remain unresolved.** The article reports 3,436 unique genes and 5,377 unique isoform–trait associations across both panels. Combining selected identities across the released workbooks after the export rule yields 4,378 distinct genes and 8,684 distinct transcript–trait pairs. The numbers 3,436 and 5,377 also occur as the separate per-tissue transcript–trait counts. That numerical coincidence cannot establish the identities in the article’s combined sets. [Study](https://doi.org/10.1038/s41588-023-01560-2) · [Cross-tissue counts](SELECTED-TABLES.json)

### Reproduce the comparison

First produce the 30 native tissue–trait outputs from the unmodified raw workbooks using the stage-wise comparison driver. In the command below, `runs/` contains a directory for each tissue and trait, with `candidate/genes.tsv` and `candidate/transcripts.tsv` inside. `families/` contains the corresponding prepared nominal tables. The script fetches and verifies the 844,168-byte discovery workbook if it is absent. [Stage-wise workflow](STAGEWISE.md) · [Workbook checksum, GCS generation and restore command](SELECTED-REFERENCE.json) · [Comparison script](../../../tools/literature/isotwas/p108_selected.py)

```sh
python3 tools/literature/isotwas/p108_selected.py P108-SupplementaryTable1.xlsx runs/ families/ selected-comparison.json
```
