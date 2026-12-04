# Combining spatial GWAS results with gsMap

`gsmap-cauchy` calculates one combined association p-value and one median p-value per spatial annotation from spot-level LD score regression results. A section can be a tissue slide or a spatially profiled sample. Each input p-value must already represent a spot-level association with the same trait. The numerical reference is gsMap v1.73.8, tagged from the August 19, 2026 commit. Neither of the two papers reported a gsMap release. [Upstream implementation](https://github.com/JianYang-Lab/gsMap/blob/7fbdcf80cb3e35a341cf1a955bb4809f3e5e6e02/src/gsMap/cauchy_combination_test.py)

## Use one or more sections

```sh
java -jar omicsmatic.jar gsmap-cauchy --annotation niche \
  --section active-slide-1.csv.gz active-slide-1.h5ad \
  --section active-slide-2.csv.gz active-slide-2.h5ad \
  --out active-lesion.csv.gz
```

The gzipped gsMap CSV supplies `spot` and `p`. Each paired annotation file supplies labels for that section's spot identifiers. The command intersects identifiers within each section, then pools the matched observations for each annotation across the supplied sections. Identical spot identifiers from different sections can designate different observations. Run separate commands for different traits or lesion conditions. The output columns are `annotation`, `p_cauchy` and `p_median`. Rows are sorted by the combined p-value. Join results by annotation when comparing tied values across platforms.

For every annotation, gsMap flags spots whose −log₁₀(*p*) is at or above the median plus three interquartile ranges. It excludes flagged spots from the Cauchy calculation only when their count is positive and strictly below the larger of 20 and 1% of the group. The median uses every matched p-value in the group. The strict inequalities matter for tied scores and small groups. [Version-specific filtering rule](https://github.com/JianYang-Lab/gsMap/blob/7fbdcf80cb3e35a341cf1a955bb4809f3e5e6e02/src/gsMap/cauchy_combination_test.py)

**Warnings and required actions.** An empty identifier intersection can produce a header-only output. Check the slide pairing and the exact spot identifiers, including numeric prefixes and leading zeros. For a small group of identical p-values, the release can filter every value and return a Cauchy p-value of 0.5 while retaining the original median. Review group size, ties and the warnings before interpreting the result. Exit 2 identifies an input or aggregation failure. Check the named input, p-value column and unique annotation index, then rerun.

## Spot-level validation against gsMap

The developers published spatial coordinates, cell annotations and −log₁₀(*p*) values for 1,032 spots in a human embryo, covering intelligence, mean corpuscular hemoglobin concentration and height. They also published schizophrenia scores for two mouse brain sections, with 41,180 coronal and 105,933 sagittal observations. These files support five independent aggregations. The five repeated spatial positions in the sagittal section designate separate source rows. [Developer study](https://doi.org/10.1038/s41586-025-08757-x) · [Human source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12095064.1/41586_2025_8757_MOESM14_ESM.xlsx) · [Mouse source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12095064.1/41586_2025_8757_MOESM18_ESM.xlsx)

The packaged Java command and the unmodified v1.73.8 routine agreed on all 132 results across 66 annotations in those five analyses. The largest absolute difference in −log₁₀(*p*) was 8.88 × 10⁻¹⁶ for the Cauchy statistic and 1.11 × 10⁻¹⁶ for the median. An earlier build failed the original numerical tolerance on five results, including a 1.72% relative difference for a very small height p-value. The released implementation corrected the upper-tail calculation and passed the same tolerance. [Per-annotation comparisons and initial discrepancies](literature/gsmap/DEVELOPER-STUDY.json) · [Input recovery](literature/gsmap/DEVELOPER-REFERENCE-GCS.json)

**Historical figure comparison.** The human source workbook supplies 1,032 spots, while the authors describe 38,562 spots across 62 sections in the full study. Figure 1c publishes 12 named tissue values per trait. A thirteenth row contains prose where its tissue label would normally appear. Supplementary Table 3 names all 13 tissues and independently identifies the corresponding three values as amnion (AM). Using the published spot worksheet, none of the 36 named Figure 1c values or the 39 annotated Table 3 values agreed to 10⁻⁶ on the −log₁₀ scale. All recalculated values and differences are retained in the comparison record. Recovering the exact contributing sections and settings is necessary for a figure-level replay. [Developer study](https://doi.org/10.1038/s41586-025-08757-x) · [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12095064.1/41586_2025_8757_MOESM6_ESM.xlsx)

**Precision near a rounding boundary.** The reference release computes an ordinary Cauchy tail by subtracting its cumulative probability from one. A one-unit rounding difference near one can change a very small reported p-value. One deliberately selected statistic gave approximately 1.6320 × 10⁻¹⁴ in the reference environment and 1.6431 × 10⁻¹⁴ with the Java range reduction, an absolute difference of 1.11 × 10⁻¹⁶. Across 2.70 million random and 6.55 million boundary-focused comparisons, the largest absolute p-value difference was 2.22 × 10⁻¹⁶. Use the pinned upstream environment when a threshold decision depends on differences this small. [Precision measurements and corner cases](literature/gsmap/CDF-TAIL.json)

## Human multiple sclerosis lesions

The authors ran gsMap jointly across eight active and four inactive lesion slides. They calculated gene specificity and spatial LD scores, ran spot-level LD score regression using European-ancestry GWAS statistics, and combined the spot results separately by lesion condition and niche. Their Results give four of the six niche associations numerically. [Study](https://doi.org/10.1038/s41588-026-02741-5) · [Article evidence](literature/gsmap/SOURCE-ROLES.json)

| Niche | Active lesions, published *p* | Inactive lesions, published *p* |
| --- | ---: | ---: |
| Vascular infiltrating | 2.9 × 10⁻¹² | 2.0 × 10⁻⁹ |
| Lesion rim | 5.0 × 10⁻¹¹ | 4.5 × 10⁻⁵ |
| Lesion core | 5.2 × 10⁻⁷ | 0.0010 |
| Periplaque white matter | 3.9 × 10⁻⁶ | 0.019 |

**Original spot-level replay remains open.** The paper identifies the source lesion atlas. Its supplement contains GWAS and HLA tables. Recalculating the niche p-values requires the authors’ per-slide spatial LDSC results and matching niche annotations. Retain active and inactive lesion membership when pooling sections. [Reported results](literature/gsmap/PAPER-RESULTS.json) · [Original lesion atlas](https://cells-test.gi.ucsc.edu/?ds=ms-subcortical-lesions)

## Human brain cortex and disease–depression factors

The authors tested 14 frontal-cortex CosMx cell annotations for four disease–depression factors and major depressive disorder (MDD). Using their threshold of *p* < 0.05/14, the public tables yield eight significant annotations for the cardiovascular factor, nine for the metabolic factor, eight for the gastrointestinal factor, nine for the immune factor and eight for MDD. The microglia.2 annotation passed this threshold only for the immune factor. [Study](https://doi.org/10.1038/s41588-026-02735-3) · [Supplementary Tables 47–51](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM4_ESM.xlsx)

All 70 annotation–trait pairs and all 140 numerical Cauchy and median values in the supplement agreed with the separately deposited Figure 5c workbook. The files contain the combined results. A new aggregation of the historical analysis needs the original spot-level regression output for each trait plus the matching cortical labels. Figure 5a uses a separate across-tissue ACAT, and Figure 5d prioritizes genes using correlation and MAGMA. [Figure 5 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM8_ESM.xlsx) · [Reproducible comparison](../tools/literature/gsmap/paper_results.py)

The public results archive contains the four rounded niche comparisons for each lesion condition and the 70 cortical cell-type results. [Generation and restore command](literature/gsmap/PAPER-REFERENCE-GCS.json)

The packaged command also matched all 15 end-to-end controls against the upstream Python release. All 25 combined p-values and 25 median or missing outcomes agreed exactly. Eight invalid-input controls returned errors and produced no result file. [Control outcomes](literature/gsmap/UPSTREAM-CONTROLS.json) · [Build and study qualification](literature/gsmap/QUALIFICATION.json)
