# Omics and GWAS catalog, 25 December 2026, revision 8

Search **4,388 reported uses** across **250 papers**, **3,968 distinct paper–tool pairs** and **1,056 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --id psych --out psych-uses
java -jar omicsmatic.jar omics-catalog search --id psych --edition 2.3.3 --out p130-psych
java -jar omicsmatic.jar omics-catalog search --id psych --edition 2.4.6.26 --out p131-psych
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r7 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## Four uses of psych

The [four new observations](tool-uses.tsv#L4386-L4389) distinguish an article's Methods from its reporting form and released analysis code. The [review](review.json) counts XML `./body//p` paragraphs and script lines starting at one.

| Observation | Article | Analysis | Version evidence |
| --- | --- | --- | --- |
| 4,385 | [P024, paragraph 95](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/#Sec61) | Compared mediation coefficients and effects between the mediation and psych packages in 645 participants. | The Methods and [reporting form](https://pmc-oa-opendata.s3.amazonaws.com/PMC13600946.1/41586_2025_9573_MOESM2_ESM.pdf#page=1) leave the psych version unspecified. |
| 4,386 | [P130, paragraph 73](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549054/#Sec22) | Estimated polychoric correlations between neuropathology traits before hierarchical clustering. | [Reporting form, page 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549054.1/41588_2024_1939_MOESM2_ESM.pdf#page=2) lists 2.3.3. |
| 4,387 | [P131, paragraph 44](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553304/#Sec15) | Used `fa` for maximum-likelihood exploratory factor analysis with oblimin rotation on the LDSC covariance matrix. | [Reporting form, page 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM2_ESM.pdf#page=1) lists 2.4.6.26. |
| 4,388 | [P150, paragraph 57](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/#Sec17) | Checked individual and overall sampling adequacy with the Kaiser–Meyer–Olkin test. | The Methods identify 2.1.9. |

**Check package attribution.** The P130 Methods list three packages together. The [released R code](https://github.com/lincoln-shade/np_phewas/blob/511a3848ce6fa58d4794496216703341fdde3236/code/manuscript/figure_S1_dendrogram.R#L7-L37) loads psych at line 7, labels 11 traits at lines 16–19, calls `polychoric` at line 30 and passes its correlation matrix to `pheatmap` at line 31. The script calls `polychoric` without an explicit package prefix. P024 names both packages without specifying a particular psych function.

See the [psych guide](../psych.md) for `psych mediate`, `psych polychoric`, `psych fa` and `psych kmo`. Check the original inputs, analysis options and study-specific assumptions before comparing results.

This edition preserves all 4,384 observations and 158 version citations from the [previous edition](../catalog-20261225-r7/README.md). The two reporting forms bring the [supplementary citations](version-evidence.tsv) to 160. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 539 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify the four added uses, supply the XML files, script and two reporting forms identified in [review.json](review.json) as `P024.xml`, `P130.xml`, `P131.xml`, `P150.xml`, `figure_S1_dendrogram.R`, `41588_2024_1939_MOESM2_ESM.pdf` and `41588_2026_2735_MOESM2_ESM.pdf` in the directory passed to the last command. The check verifies file hashes, article paragraphs and R call sites. Review the version text on the cited PDF pages visually.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r8
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r8 --sources SOURCE_DIRECTORY
```
