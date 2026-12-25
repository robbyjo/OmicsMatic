# Omics and GWAS catalog, 25 December 2026, revision 9

Search **4,393 reported uses** across **250 papers**, **3,970 distinct paper–tool pairs** and **1,058 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P155 --id gamlss --out count-and-survival-models
java -jar omicsmatic.jar omics-catalog search --paper P155 --tool gamlss.cens --out censoring
java -jar omicsmatic.jar omics-catalog search --paper P155 --id review-survival --out survival
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r8 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## Five tool uses in the P155 mouse study

**Two figure captions differ from the released code.** For [Fig. 4b](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/#Fig4), the caption describes Poisson regression. The script fits a negative binomial type I model with a coefficient for log time. For [Fig. 2e](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/#Fig2), the caption reports a two-sided Mann–Whitney–Wilcoxon test. The script runs a log-rank test. Keep results from the two tests separate.

The [new observations](tool-uses.tsv#L4390-L4394) identify what the scripts do. None of the three package versions was reported. The [review](review.json) lists the source files, hashes and one-based line numbers.

| Observation | Package | Source and role |
| --- | --- | --- |
| 4,389 | gamlss | [Fig4b.r, lines 24 and 33](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig4b.r#L24-L33) models metastasis counts by group and log days since injection. The group comparisons use refits with different reference levels. |
| 4,390 | gamlss | [Fig4c.r, lines 34–35](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig4c.r#L34-L35) fits a right-censored lognormal model with group-specific location and scale to compare median survival. |
| 4,391 | gamlss.cens | [Fig4c.r, lines 20–21](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig4c.r#L20-L21) generates the right-censored family `LOGNOrc` for that model. |
| 4,392 | survival | [Fig4c.r, lines 61–71](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig4c.r#L61-L71) calls `survfit` for group Kaplan–Meier curves and censoring marks. The fitted medians come from the lognormal model. |
| 4,393 | survival | [Fig2e.r, line 70](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig2e.r#L70) uses `survdiff` for the log-rank comparison. `Surv(n.day)` treats all times as events. |

See the [GAMLSS guide](../gamlss.md) for `gamlss nbi`, the `gamlss poisson` sensitivity analysis and `gamlss logno-rc`. The [survival guide](../r-survival/NATIVE.md) covers `r-survival km` and `r-survival logrank --rho 0`. Check censoring indicators and the reference group before comparing estimates. P155's earlier survival record covers a separate TCGA comparison.

This edition preserves all 4,388 observation IDs from the [previous edition](../catalog-20261225-r8/README.md). All 160 [supplementary citations](version-evidence.tsv) and eight version differences remain unchanged.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 541 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify the five added uses and the figure captions, save the exact files in [review.json](review.json) under `SOURCE_DIRECTORY` as `P155.xml`, `code/Fig4b.r`, `code/Fig4c.r` and `code/Fig2e.r`. The last command checks hashes, captions and R call sites without running the scripts.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r9
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r9 --sources SOURCE_DIRECTORY
```
