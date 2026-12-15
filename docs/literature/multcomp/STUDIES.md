# Multiple comparisons in three studies

Seven observations connect the R package multcomp to three articles. The packaged commands expose the original single-step adjustment and simultaneous confidence intervals for correlated contrasts. [Command options and runtime requirements](../../multcomp.md)

| Study | Input and comparison | Upstream release |
| --- | --- | --- |
| P087, chronic liver disease | Two sets of macrophage densities in 46 human liver samples. Compare ARLD, MASLD, PBC and PSC with the ten controls. | 1.4-29, reported by the paper |
| P155, tumor growth | Two released mouse mixed-effects fits. Four contrasts in the 179-measurement, 47-mouse fit and three in the 54-measurement, 19-mouse fit. | 1.4-26 used for verification. The paper leaves the edition unspecified. |
| R018, mutant allele dosage and survival | The authors tested one contrast per Cox fit. The baseline comparison is mutant versus wild type. The dosage comparison is PMK versus BK. | 1.4-26, reported by the paper |

**P087 figure warning.** The Methods specifies one-way ANOVA followed by Dunnett comparisons with control. The Extended Data Fig. 6 caption and the deposited plotting notebook specify Kruskal–Wallis and pairwise Wilcoxon rank-sum tests with Benjamini–Hochberg adjustment. The Dunnett calculations evaluate the Methods on the two released sheets. Use the rank-based procedure to interpret the published stars. [Paper and Extended Data Fig. 6](https://doi.org/10.1038/s41588-026-02774-w)

**P155 historical scope.** The paper describes multiplicity-adjusted Wald comparisons with HNF4G-KO-GSK for growth lag and slope. The Fig3g and Fig4a scripts expose comparison matrices and fitted models for two concrete checks. Their filenames identify the released analysis. [Article](https://doi.org/10.1038/s41588-025-02389-7) · [Fig3g source](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig3g.r#L83-L85) · [Fig4a source](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig4a.r#L72-L74)

**R018 models.** The archived script applies `classMUT = 0` and `classPMK - classBK = 0` in separate calls. Each is a single two-sided hypothesis. The original Cox command accepts the contrast definitions alongside the model. [Article](https://doi.org/10.1038/s41588-026-02666-z) · [Authors’ scripts](https://zenodo.org/records/20038793/files/scripts.zip) · [Cox fits and diagnostics](../r-survival/PUBLIC-STUDY-USES.md)

## Packaged study comparisons

Each package produced 15 estimates with simultaneous 95% intervals and adjusted P values. The independent control called the original R methods directly on the released data or fitted model. The two liver sheets agreed in all six output columns. Across the two mouse models, the largest absolute difference was 5.33 × 10⁻¹⁵. The comparison seed was 125. The mouse scripts also record a seed of 1 for their historical analyses. [All estimates, intervals and errors](PUBLIC-STUDY-RESULTS.json) · [Comparison program](../../../tools/literature/multcomp_study_compare.py)

| Liver source sheet | Comparison with control | Density difference | Simultaneous 95% interval | Adjusted P |
| --- | --- | ---: | --- | ---: |
| 6A | ARLD - Control | 49.21 | -4.84 to 103.3 | 0.08384 |
| 6A | MASLD - Control | 76.83 | 27.36 to 126.3 | 0.001051 |
| 6A | PBC - Control | 68.9 | 13.1 to 124.7 | 0.01102 |
| 6A | PSC - Control | 44.67 | -16.08 to 105.4 | 0.2071 |
| 6B | ARLD - Control | 67.84 | -23.79 to 159.5 | 0.202 |
| 6B | MASLD - Control | 114.1 | 30.16 to 197.9 | 0.004549 |
| 6B | PBC - Control | 155.8 | 61.16 to 250.4 | 0.0004915 |
| 6B | PSC - Control | 47.83 | -55.16 to 150.8 | 0.5959 |

**Numerical reproducibility.** Keep the original contrast row order and coefficient precision when reproducing a saved analysis. With a different contrast order and 15-digit inputs, the largest adjusted P-value difference in the four-contrast mouse model was 0.00000224. That run reported a multivariate integration error estimate of 0.000919. The reordered run and its diagnostics were retained for comparison.
