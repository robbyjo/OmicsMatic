# P096 temporal cortex markers across brain maturation

Steyn et al. profiled nuclei from pediatric and adult human temporal cortex. They used NS-Forest to find small marker panels for annotated cortical cell types within each age cohort. Supplementary Data 5 reports the selected genes and their panel F-beta scores. Supplementary Data 7 reports subtype counts and shared or age-specific expanded-marker counts. Supplementary Data 8 lists the expanded genes whose NS-Forest binary scores exceeded 0.7. [Nature Genetics paper](https://doi.org/10.1038/s41588-024-01990-6) · [Analysis scripts](https://zenodo.org/records/13321265) · [Public annotated snRNA-seq data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280569)

| Published quantity | Pediatric | Adult |
|---|---:|---:|
| Nuclei in the downsampled series | 28,026 | 28,026 |
| Subtypes in Data 7 | 75 | 75 |
| Subtypes with a minimal panel in Data 5 | 74 | 75 |
| Subtype–gene marker pairs | 202 | 196 |
| Distinct marker gene symbols | 157 | 153 |

Across ages, 68 subtype–gene pairs and 76 gene symbols are shared. The union contains 234 symbols. All genes within a reported panel carry the same published F-beta. Data 7 lists 13 pediatric nuclei in `Exc L2-4 LINC00507 GLP2R`; Data 5 gives no pediatric minimal panel for that subtype. Its panel score remains blank. The first Data 5 sheet evaluates 141 external reference marker–subtype pairs with Seurat differential-expression tests. Those p-values measure a different quantity from NS-Forest panel performance. [Minimal markers and reference tests](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631765.1/41588_2024_1990_MOESM7_ESM.xlsx) · [Published subtype counts](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631765.1/41588_2024_1990_MOESM9_ESM.xlsx)

## Import the study tables

```sh
java -jar omicsmatic.jar nsforest study \
  --markers 41588_2024_1990_MOESM7_ESM.xlsx \
  --counts 41588_2024_1990_MOESM9_ESM.xlsx \
  --binary-markers 41588_2024_1990_MOESM10_ESM.xlsx --out cortex-markers
```

`minimal_markers.tsv` retains source rows, original panel scores and annotation flags. `subtype_scores.tsv` lists all cohort–subtype combinations and their nuclei, genes and reported scores. `reference_marker_tests.tsv` and `published_counts.tsv` retain the external-gene test statistics and per-subtype count reports. The optional Data 8 input produces `binary_markers.tsv`. The 75 sheets contain 1,513 shared, 812 pediatric-specific and 904 adult-specific subtype–gene records, which agree with all 225 category counts in Data 7. [Expanded marker lists](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631765.1/41588_2024_1990_MOESM10_ESM.xlsx)

Add `--compare-pediatric NSForest_markers.csv` and/or `--compare-adult NSForest_markers.csv` to compare unmodified original marker tables with the respective published cohort. Each CSV must contain `clusterName`, `markerGene` and `score`. The comparison retains the exact subtype and gene, both source scores, their difference on shared pairs and the presence of each subtype in the supplied run. For a run on selected subtypes, a `published_only` row with `subtype_present_in_run=false` means the supplied CSV contains no result for that subtype. Marker rediscovery can be evaluated only within subtypes the run actually targeted.

The packaged importer matched all 398 minimal-marker rows, 150 age-by-subtype summaries, 141 external reference tests and 3,229 expanded-marker entries. Original NS-Forest 1,000-tree runs on separate pediatric and adult 144-nucleus slices returned four subtype–gene pairs per cohort. In each cohort, three pairs matched the corresponding published table and one occurred only in the new run. The authors’ 30,000-tree script returned one shared astrocyte marker on the pediatric slice. Each slice included 48 nuclei in each of three subtypes across six donors and only the 234 genes present in the published minimal panels. These comparisons validate the importer on real original program output. [Packaged comparisons and checksums](STUDY-VALIDATION.json)

A separate fit used every pediatric nucleus and RNA feature in the reconstructed cohort (28,026 nuclei and 32,037 genes). It queried one subtype, `Astro L1-6 FGFR3 SLC14A1`, with 2,462 target nuclei. Using 24 trees, the original engine selected ADGRV1 and SLC1A3, the exact two genes in the published 30,000-tree panel. The measured F-beta was 0.8575164501434115 and the published value was 0.857516450143411. The remaining 200 published marker rows belong to 73 subtypes outside this fit. [All-gene target comparison](STUDY-VALIDATION.json)

The paper gives median F-beta scores of 0.55 for pediatric and 0.6 for adult subtypes. Counting each reported subtype once yields worksheet medians of 0.557523 and 0.609756. Counting each marker row yields 0.543478 and 0.598635. The original analysis does not identify a rounding or weighting rule that explains the reported summaries. [Full-precision worksheet summaries](STUDY-VALIDATION.json)

## Reconstruct the expression inputs

The public GSE280569 Seurat object contains 144,438 annotated temporal-cortex nuclei and 32,037 RNA features. The deposited version is 4.0.2. The normalized `RNA/data` slot supplies expression. In the deposited metadata, `biological_replicate`, `age_group` and `high_resolution_MTG_annotation` correspond to the authors’ Script 14/15 donor, age and subtype fields. The pediatric group is labeled `Paediatric` in GEO, while Script 14 calls it `Juvenile`. GSE280570 holds Visium data. The separately mentioned HCA mirror uses managed access. [GEO snRNA-seq deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280569) · [Author Script 14](https://zenodo.org/records/13321265/files/Script_14.R?download=1) · [Verified public source versions](STUDY-REFERENCES.json)

**Use the measured donor minimum when reconstructing the sample.** The paper’s Methods state 4,865 nuclei per specimen. Script 14 comments 4,671. The smallest of the 12 biological replicates in the public object contains exactly 4,671 nuclei. Using the Seurat default seed of one, sampling without replacement in identity order and restoring the source cell order produced the published counts for all 150 cohort–subtype combinations. This verifies the counts. The historical selected cell barcode roster was unavailable for an identity comparison. All 234 published symbols were present, and the resulting pediatric and adult cohorts each have 28,026 nuclei. [Seurat identity selection](https://github.com/satijalab/seurat-object/blob/v4.0.2/R/seurat.R) · [Expression preparation](../../../tools/literature/ns-forest/prepare_p096_expression.R)

The two exported H5AD files preserve 57,296,389 pediatric and 57,623,142 adult stored normalized RNA values, all checked against the original sparse matrix slots. The 234-marker expression tables also matched independently for each of the 56,052 selected nuclei. The full-cohort panel evaluation reproduced all 149 reported panel F-beta values within 10⁻¹² and matched each confusion-matrix count between native scoring and the original method. The private archive retains the reconstructed selected-cell roster, all 150 count comparisons and the measured adult subset results. [Expression verification](STUDY-EXPRESSION.json) · [149 fixed-panel checks](PANEL-VALIDATION.json) · [Private archive and restoration](STUDY-ARCHIVE.json)

The study reports 30,000 trees, a positive median expression requirement, up to 15 forest-ranked genes, six candidates for subset scoring and F-beta with beta 0.5. Its released Script 15 also specifies ten binary-ranked genes and an RF seed of 123456. A rerun on a reduced gene or cell set evaluates that stated input. The original final invocation and exact historic software environment were unavailable. [Author Script 15](https://zenodo.org/records/13321265/files/Script_15.py?download=1)

**Missing inputs or invalid files.** Exit 3 records a skipped run. Restore the named supplement or original CSV, then retry in a new directory. Exit 2 records a failed run. Check the workbook edition, worksheet names, score values and CSV column names. Read `WARNINGS.md` and `analysis-status.json` in the output directory.
