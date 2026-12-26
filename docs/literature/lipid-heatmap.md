# Lipid effects across traits

[R034, Methods and Extended Data Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10990933/) compares the effects of variants on lipid and apolipoprotein traits. Supply a tab-separated matrix with a unique SNP in the first column and one complete column of finite effects per trait. Include a nonzero ApoB effect for every SNP. Align all entries in each row to the same effect allele and use comparable units. Apply any significance criteria before running.

## Compare variant profiles

Run the Java command with at least two SNPs and three traits including ApoB. It accepts up to 2,000 SNPs and two million effect values. It writes one row per unordered pair, so the output grows quadratically. This step needs no R installation.

`betas.tsv`

```text
SNP	ApoB	XS-VLDL-P	IDL-P	S-LDL-P
A	1	-1	0	0
B	-2	1	1	0
C	1	0	-1	0
D	1	-1	0	0
```

`regions.tsv`

```text
SNP	region	priority
C	L1	3
D	L2	1
B	L1	2
A	L1	1
```

```sh
java -jar omicsmatic.jar lipid-heatmap profiles --input betas.tsv --regions regions.tsv --out review
```

Each row is oriented toward increasing ApoB. The command records the scaled effects and tied maxima as described below. It computes signed Pearson correlation across the traits. A positive row scale cancels in this calculation. Java subtracts a decimal offset before normalizing each profile to preserve small differences. Near the threshold it checks the original decimal products to distinguish strict inequality from equality.

* Read `profiles.tsv` for the signed coefficient, trait count, similarity and region status. The `similar` flag uses **r > 0.5** even when the displayed coefficient rounds to 0.5. A negative correlation never passes. A constant profile gives `NA` and `CONSTANT`.
* Omit `--regions` to compare every pair without selection. Supply only `SNP` and `region` to flag similar pairs in the same region for review. Include each SNP exactly once. Across regions, even identical profiles have status `DIFFERENT_REGION`.
* Add `priority` only to select representatives. Supply distinct positive integers within each region. The command processes smaller numbers first and drops a row only if it matches a previously retained row in that region. This ordering is a user choice. Correlation above a threshold is not transitive. Review `decisions.tsv` for the first matching representative. `selected.tsv` contains retained original effects in input order. In this example A represents B, A and C have exactly r = 0.5, and D is in a separate region. A, C and D remain.

**Interpretation.** This statistic describes the shape of effect profiles. It does not estimate linkage disequilibrium or establish a shared causal variant. A few traits and reporting only significant results can strongly affect correlations. Check `WARNINGS.md` before using any selections.

**SKIP3** means restore the missing input or its read permission if allowed. Otherwise skip this analysis. **FAIL2** means check the diagnostic, column names, effect values, variant and region IDs and any priorities. For constant profiles, omit priority and review the data first. Retry in a new output directory.

### Published data check

Use Python 3.11+ and R with its standard stats package to repeat the [comparison](lipid-heatmap/PROFILES.json). Download the [original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx). Run the [verifier](../../tools/literature/lipid_profiles/verify.py) with its [R reference](../../tools/literature/lipid_profiles/reference.R) in the same directory.

```sh
python tools/literature/lipid_profiles/verify.py --workbook 41586_2024_7148_MOESM6_ESM.xlsx --jar omicsmatic.jar --out comparison
```

The verifier checks the workbook digest and uses complete observations for ApoB, XS-VLDL-P, IDL-P and S-LDL-P. It matches Table S8 by variant, trait, region, phenotype and alleles against the 16 complete profiles from Table S5. Inspect `alignment.tsv` for 40 direct effects, 20 sign reversals and four missing effects. No missing values were filled.

| Source | Complete profiles | Pairs | r > 0.5 | Negative r |
| --- | ---: | ---: | ---: | ---: |
| Table S5 | 16 of 116 | 120 | 42 | 48 |
| Table S8, UK Biobank | 15 of 16 | 105 | 35 | 43 |

The maximum absolute difference from R 4.6.1 was below 4 × 10⁻¹⁵. All 225 published pairs were across regions. The same-region comparison and representative ordering were tested separately with synthetic profiles. The full study panel, original filtering and representative ordering remain unverified.

## Cluster selected variants

Use one already selected variant per row. The cluster command requires at least two SNPs and two traits including ApoB. If you requested selection, inspect and pass `review/selected.tsv` when at least two SNPs remain.

```text
SNP	ApoB	IDL-P	S-LDL-P
rs1	-0.2	0.4	-0.3
rs2	0.5	0.1	0.2
```

```sh
java -jar omicsmatic.jar lipid-heatmap cluster --input betas.tsv --rscript Rscript --out run
```

The Java step orients each row toward increased ApoB and divides by that row's largest absolute beta across all supplied measures. The scaled matrix stays in input order. Review `maxima.tsv` for the denominator, sign reversals and all tied maxima. Asterisks mark these maxima on `heatmap.pdf`. `row-order.tsv` records the returned R row permutation, starting at the bottom of the image. Column order stays fixed.

The R provider uses gplots heatmap.2 with Euclidean distances, complete linkage and default row reordering. The color ramp and device size are display choices. The article does not specify all clustering and graphics parameters. Changing the selected matrix changes the denominator and clustering.

## Validation and recovery

Run `verify.py` in the matching subdirectory with Python 3.11+, openpyxl and pypdf. Pass `--java`, `--jar`, `--rscript`, `--work NEW`, `--receipt NEW.json`, `--workbook` ([supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx)) and `--archive` ([gplots 3.0.3](https://cran.r-project.org/src/contrib/Archive/gplots/gplots_3.0.3.tar.gz)). It compares every scaled value, the maxima and the exact row order for complete Table S5 variant and allele matches across ApoB, XS-VLDL-P, IDL-P and S-LDL-P. That table reports significant results only. No unreported association is set to zero.

**Scope warning.** The comparison covers a complete subset of the published table. The full 134-locus matrix is unavailable here. The installed provider was gplots 3.3.0. The archived 3.0.3 package calls a defunct function outside its heatmap code on R 4.6.1. The reference loads the unmodified 3.0.3 heatmap.2 source with gtools and the registered R dendrogram plotting method. The evaluated subset contains 16 SNPs and four traits.

**SKIP3** means restore the input or install gplots in the selected R library. **FAIL2** means inspect the diagnostic, check for duplicate IDs, zero ApoB, missing effects, incompatible R code or invalid output, then retry in a fresh directory. Review `WARNINGS.md` and any `provider.log` before interpreting the plot.
