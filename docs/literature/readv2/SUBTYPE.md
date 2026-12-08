# READv2 relationship and first-degree classification

The native classifier uses the ordered degree boundaries in the original 2.1.1 release. At a shared boundary, the first matching degree in the source table wins. The default range for third-degree relatives is normalized P0 from 0.90625 through 0.953125, inclusive. Evidence below 3,000 expected mismatches in that range yields the source label `Unrelated/Consistent with Third Degree`. The optional `--2pow` chooses the alternative degree cutoffs used by the original caller. [Pinned source](https://github.com/GuntherLab/READv2/blob/73739bef65b3725315417e70ad8edf6aca21f7b3/READ2.py)

For first-degree pairs, READv2 counts 20 Mb windows with normalized P0 strictly below 0.625 or above 0.90625 under default settings. It divides by the number of windows containing genotypes in both people. It derives boundaries from adjacent changes in the integer physical-position bin, ignores chromosome names for boundary detection, and counts the boundary SNP in both adjacent slices. These choices matter when regenerating window results.

| Fraction of covered windows outside the range | Source subtype when overlap × normalization ≥10,000 |
| --- | --- |
| ≤0.30 | Parent-offspring |
| >0.30 and <0.35 | N/A |
| ≥0.35 and <0.60 | Siblings |
| ≥0.60 | NotApplicable |

The source returns `N/A` for first-degree pairs below 10,000 expected mismatches and for other degrees. Z scores express the absolute distance from an applicable boundary in units of the normalized P0 standard error. A zero standard error can give `inf` or `nan`. [Release and usage](https://github.com/GuntherLab/READv2)

**Read the 95% interval on the correct scale.** The 2.1.1 column labelled `KinshipCoefficient_95percCI[min,max]` actually contains normalized P0 ±1.96 standard errors. Kinship equals 1 − normalized P0. For a source interval [lower, upper], the kinship bounds are [1 − upper, 1 − lower]. The Rivollat table in the method paper uses the kinship scale. Every one of its 4,371 intervals matched after this conversion within 10⁻¹⁰. [Native comparison](SUBTYPE-PUBLICATION.json) · [Method paper](https://doi.org/10.1186/s13059-024-03350-3)

## Published Gurgy families

The method authors deposited results for all 4,371 pairs among 94 people at Gurgy. Classification from their normalized P0, standard errors, effective SNP counts and window fractions reproduced all 4,371 relationship labels and first-degree subtypes. Of 87 first-degree pairs, 41 were siblings, 41 parent–offspring and five unresolved. Four unresolved pairs fell below 10,000 expected mismatches, and one had an intermediate fraction of windows. All 4,797 numeric Z scores agreed within 10⁻⁹. The paper describes 86 first-degree pairs from the previous READv1 analysis and one further pair in the reanalysis. This comparison uses the published summaries. The individual genotype calls and per-window P0 values were outside its scope. [Public workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11318251.1/13059_2024_3350_MOESM2_ESM.xlsx) · [Method paper](https://doi.org/10.1186/s13059-024-03350-3) · [Scientific recovery](SUBTYPE-RETENTION.json)
