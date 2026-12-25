# Omics and GWAS catalog, 25 December 2026, revision 7

Search **4,384 reported uses** across **250 papers**, **3,964 distinct paper–tool pairs** and **1,055 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P155 --id nlme --out p155-models
java -jar omicsmatic.jar omics-catalog search --id nlme --search Fig2f --out p155-fig2f
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r6 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## Mouse growth curves in P155

The [four new observations](tool-uses.tsv#L4382-L4385) describe one paper and one R package, nlme. The authors did not specify the package version. The [review](review.json) counts XML `./body//p` paragraphs and script lines starting at one.

**Check the figure labels before comparing results.** The Methods name Figures 2c and 4e. The released scripts identify Figures 2f, 3g and 4a. The catalog keeps those labels separate. The script filenames identify the fitted models below.

| Observation | Evidence | Reported analysis of mouse tumor volume |
| --- | --- | --- |
| 4,381 | [Methods, Growth curves, paragraph 60](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/#Sec34) | The authors used `lme` and describe an iterative bootstrap for small samples with left truncation. |
| 4,382 | [Fig2f.r, line 25](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig2f.r#L25) and [lines 75–76](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig2f.r#L75-L76) | The cube-root models have mouse-specific intercepts. The script refits the day-only and group-by-day models from restricted maximum likelihood to maximum likelihood for the nested likelihood-ratio test. |
| 4,383 | [Fig3g.r, line 26](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig3g.r#L26) | The cube-root model uses five supplied predictors and a correlated random intercept and day slope for each mouse. |
| 4,384 | [Fig4a.r, lines 25–32](https://github.com/igorchern/jclabcode/blob/9959035b61bc83ef55df2bc9d73ccb0938ad5daa/RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/code/Fig4a.r#L25-L32) | The model uses the natural logarithm of one plus volume, four group-specific day effects and a random slope for each mouse without a random intercept. |

**Skip the iterative bootstrap and lag selection.** The Java command does not implement these steps. In particular, the five predictors for Fig3g are already present in the released data. Fitting them does not verify the lag search described in the [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/#Sec34). Consult the [longitudinal model guide](../longitudinal.md) and `nlme --help` for supported fits.

The [previous edition](../catalog-20261225-r6/README.md), all 4,380 previous observation IDs and the 158 [supplementary citations](version-evidence.tsv) are unchanged. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 538 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify the four added uses, supply the XML and scripts identified in [review.json](review.json) as `P155.xml`, `P155-Fig2f.r`, `P155-Fig3g.r` and `P155-Fig4a.r` in the directory passed to the last command.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r7
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r7 --sources XML_DIRECTORY
```
