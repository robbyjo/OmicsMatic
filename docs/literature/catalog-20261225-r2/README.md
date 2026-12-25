# Omics and GWAS catalog, 25 December 2026, revision 2

Search **4,364 reported uses** across **250 papers**, **3,951 distinct paper–tool pairs** and **1,048 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P042 --id genefu --out subtyping
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## P042 intrinsic subtyping

[Observation 4,364](tool-uses.tsv#L4365) records the use of `genefu` for the five PAM50 breast cancer subtypes. The [methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/#Sec19) describe removing duplicates and missing values from gene expression data before applying `molecular.subtyping`. The authors do not name a package release. For the Java classifier, verify the chosen model, gene mapping and prepared expression matrix against the [guide](../genefu.md). A model check does not establish that the original patient calls have been reproduced.

The [source review](review.json) identifies paragraph 62, counting XML `./body//p` elements from one. Paragraph 63 describes a separate analysis using [iC10](../ic10.md) on log2 copy number ratios. Keep these classifications distinct. The [previous edition](../catalog-20261225/README.md), all 4,363 previous observation IDs and the 158 [supplementary citations](version-evidence.tsv) are unchanged. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 531 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify the original article, supply the XML identified in [review.json](review.json) as `P042.xml` in the directory passed to the last command.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r2
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r2 --sources XML_DIRECTORY
```
