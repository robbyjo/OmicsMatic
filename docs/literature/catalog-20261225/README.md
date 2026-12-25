# Omics and GWAS catalog, 25 December 2026

Search **4,363 reported uses** across **250 papers**, **3,950 distinct paper–tool pairs** and **1,047 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P042 --id ic10 --out subtyping
java -jar omicsmatic.jar omics-catalog search --snapshot 20261224-r2 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## P042 breast cancer subtyping

[Observation 4,363](tool-uses.tsv#L4364) records the iC10 R package for assigning breast cancer samples to integrative clusters. The [article’s breast cancer subtyping section](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/#Sec19) describes log2 copy number ratios and default parameters. The package release was unspecified. The study also describes the method’s origins in integrated data. Do not infer that an expression matrix was supplied for this call.

See the [adapter guide](../ic10.md) for input requirements. If the R packages are unavailable, skip classification. The [source review](review.json) identifies paragraph 63, counting XML `./body//p` elements from one. The [previous edition](../catalog-20261224-r2/README.md), all 4,362 previous observation IDs and the 158 [supplementary citations](version-evidence.tsv) are unchanged. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 530 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify the original article, supply the XML identified in [review.json](review.json) as `P042.xml` in the directory passed to the last command.

```sh
python tools/literature/roll_catalog.py --edition 20261225
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225 --sources XML_DIRECTORY
```
