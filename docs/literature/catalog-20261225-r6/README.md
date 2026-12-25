# Omics and GWAS catalog, 25 December 2026, revision 6

Search **4,380 reported uses** across **250 papers**, **3,963 distinct paper–tool pairs** and **1,054 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P173 --id epismoker --out p173-ssc
java -jar omicsmatic.jar omics-catalog search --paper P173 --id bacon --edition 1.18.0 --out p173-bacon
java -jar omicsmatic.jar omics-catalog search --paper R024 --id bacon --out r024-bacon
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r5 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## Methylation scores and inflation

The [six new observations](tool-uses.tsv#L4376-L4381) separate estimation of a smoking covariate from comparisons and corrections of test statistic inflation. The [review](review.json) counts XML `./body//p` paragraphs starting at one.

| Observation | Source | Tool | Reported operation |
| --- | --- | --- | --- |
| 4,375 | [P173, paragraph 12](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739919/#sec2.7) | EpiSmokEr | Used SSc to calculate a weighted score across 187 CpG sites and included the score as a covariate in OSCA. |
| 4,376 | [P173, paragraph 12](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739919/#sec2.7) | bacon 1.18.0 | Adjusted for bias and inflation in the EWAS results for each of six metabolic traits after including 20 methylation principal components. |
| 4,377 | [P238, paragraph 35](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339621/#sec3.4) | bacon | Compared inflation estimates from SpliTWAS and TWAS in BrainGVEX alongside genomic control. |
| 4,378 | [R024, paragraph 82](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/#sec3.9) | bacon | Compared calibration against variance control for a simulated polygenic null trait across gene, metabolite and brain feature associations. |
| 4,379 | [R024, paragraph 87](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/#sec3.10) | bacon | Assessed precision and recall in simulations with causal genes. |
| 4,380 | [R024, paragraph 92](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/#sec3.12) | bacon | Compared the two correction methods in TWAS results for 110 real traits. |

Consult the [EWAS guide](../ewas.md), `epismoker --help` and `bacon --help` before running a new analysis. Check that the methylation input covers the required CpGs and that each set of association statistics corresponds to the intended model. Only P173 reports a bacon release. The other version fields remain blank. P238 reports an inflation comparison without establishing that the authors corrected their association results.

The [previous edition](../catalog-20261225-r5/README.md), all 4,374 previous observation IDs and the 158 [supplementary citations](version-evidence.tsv) are unchanged. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 537 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify all six added uses, supply the XML files identified in [review.json](review.json) as `P173.xml`, `P238.xml` and `R024.xml` in the directory passed to the last command.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r6
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r6 --sources XML_DIRECTORY
```
