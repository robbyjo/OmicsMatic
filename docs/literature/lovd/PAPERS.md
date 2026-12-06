# LOVD in two published variant studies

The fixed 250-paper review identified two applied uses. The APC study merged dated InSiGHT LOVD and ClinVar records before expert reclassification. The JAG1 study used LOVD as one source of positive and negative controls for a membrane-expression assay. The packaged comparisons below use the variants, identifiers, and assertions actually released by each study. [Full-text source audit](PAPERS-SOURCE-ROLES.json) · [Command guide](README.md)

## P206 · APC variant reclassification

Table S2 gives 190 structural and 10,038 nonstructural rows. Of the 10,228 total, 8,341 name ClinVar alone, 1,107 name InSiGHT LOVD alone, and 780 name both. These memberships reproduce the main article’s 9,121 ClinVar and 1,887 LOVD rows. For the LOVD-only rows the original identifier field contains 1,098 identifiers beginning with `APC_` and nine beginning with `chr5_`. Every shared row gives one numeric ClinVar identifier and one prior assertion. The supplement provides no second LOVD identifier or independently reported prior assertion for those shared rows. [Article and Fig. 4](https://doi.org/10.1016/j.ajhg.2024.09.002) · [Original Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568752.1/mmc2.xlsx)

Table S1 dates the ClinVar data to 21 March 2022 and the LOVD data to 12 May 2022. It reports 5,663 LOVD submissions and 1,877 unique records. This inventory differs by ten from the 1,887 LOVD-attributed rows in the main paper and Table S2. The supplement does not establish which records account for this difference. The replay preserves the deposited HGVS strings, including transcript versions, and both source labels on shared rows. A historical database snapshot would be needed to verify the original export for every identifier. [Table S1 and Fig. S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568752.1/mmc1.pdf)

| Table S2 checkpoint | Benign or likely benign | Uncertain significance | Pathogenic or likely pathogenic |
| --- | ---: | ---: | ---: |
| Prior assertion | 1,819 | 6,142 | 2,267 |
| Initial algorithm/pilot classification, column Q | 4,175 | 3,866 | 2,187 |
| After the 40 reported follow-up assertions in column S | 4,174 | 3,843 | 2,211 |

Of 6,142 previously uncertain variants, 2,441 moved to benign or likely benign and 51 to pathogenic or likely pathogenic at the initial checkpoint. This accounts for the article’s 41% resolved. In the other direction, 86 benign or likely benign and 130 pathogenic or likely pathogenic rows became uncertain. The net decrease of 2,276 uncertain assertions reproduces the reported 37% reduction. The optional follow-up column yields a separate total after targeted manual review. One published entry uses the spelling “Uncertain signifiance.” The program retains that text and groups it with uncertain significance. It reports the published assertions and criteria with each row. [All source-specific transitions and counts](STUDY-COMPARISON.json)

## P232 · JAG1 assay calibration

Table S2 supplies the chromosome 20 position, reference and alternate allele for each control and names its source. On the study’s GRCh38 coordinates, 106 of 111 benign controls and 69 of 70 pathogenic controls have an exact allele match in the 2,832-row membrane-expression table. The six unmatched controls stay in the output. All eight LOVD-sourced controls match. The source workbook gives their protein descriptions and alleles, with no LOVD record accessions or historical export date. [Article and methods](https://doi.org/10.1016/j.ajhg.2024.06.011) · [Control tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339624.1/mmc3.xlsx) · [Membrane-expression scores](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339624.1/mmc2.xlsx)

| Source truth label | Matched controls | Normal expression | Likely abnormal expression | Abnormal expression |
| --- | ---: | ---: | ---: | ---: |
| Benign, all sources | 106 | 100 | 4 | 2 |
| Pathogenic, all sources | 69 | 24 | 13 | 32 |
| Benign, LOVD only | 2 | 2 | 0 | 0 |
| Pathogenic, LOVD only | 6 | 2 | 3 | 1 |

The conditional frequency ratio for abnormal expression is (32/69)/(2/106), or **24.6**. At the less stringent threshold, including both abnormal and likely abnormal measurements, it is (45/69)/(6/106), or **11.5**. Both reproduce the paper’s rounded OddsPath values. Across all 2,832 tested alleles, the released table contains 277 abnormal, 209 likely abnormal and 2,346 normal measurements. Assay outcomes remain separate columns from the authors’ control classifications. [Independent joins, source strata and calculated ratios](STUDY-COMPARISON.json)

## Reproduce the comparisons

Use the versioned restore commands for the four original public supplements or run the material-restoration script. The Java commands write all published APC study rows with their three classifications and every JAG1 control with matching assay values. The independent Python reader compares every reported field from the actual workbooks and derives the source-specific count tables. Set `STUDY_DIR` to a new output location. [Reference generations and SHA-256 checksums](STUDY-REFERENCES.json) · [Verification scripts](../../../tools/literature/lovd/)

```sh
python studies_materials.py --refs "$REFS" --out "$REFS/source-manifest.json"
python studies_compare.py --refs "$REFS" --jar "$JAR" --out "$STUDY_DIR"
```
