# Omics and GWAS catalog, 25 December 2026, revision 4

Search **4,372 reported uses** across **250 papers**, **3,957 distinct paper–tool pairs** and **1,050 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --id ipa --out ipa-uses
java -jar omicsmatic.jar omics-catalog search --paper P007 --id ipa --out p007-ipa
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r3 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## Ingenuity Pathway Analysis

The five articles contain [six uses of IPA](tool-uses.tsv#L4368). The [source review](review.json) counts paragraphs from one in the XML `./body//p` sequence.

| Observation | Evidence | What the authors used IPA for |
| --- | --- | --- |
| 4,367 | [P007, paragraph 17](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668659/#Sec4) | Compared enrichment for genes linked to differentially active regulatory elements in the reporter assay with genes linked to other active elements. No separate release was specified for this comparison. |
| 4,368 | [P007, paragraph 70](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668659/#Sec26) | Used fold changes and FDR-adjusted P values for 4,463 differentially expressed genes in release 159584291, dated 6 May 2026. |
| 4,369 | [P014, paragraph 74](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/#Sec24) | Examined pathways, functions and networks of endogenous metabolites using human, mouse and rat databases. |
| 4,370 | [P215, paragraph 26](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480806/#sec2.18) and [paragraphs 43–44](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480806/#sec3.3) | Reported pathway enrichment for upregulated and downregulated genes separately at day 10 in CSS cell lines. |
| 4,371 | [P233, paragraph 20](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461018/#sec2.6) | Compared activation Z scores across stromal, endothelial and perivascular cells in version 01-22-01. |
| 4,372 | [P239, paragraph 12](https://pmc.ncbi.nlm.nih.gov/articles/PMC12335671/#S7) | Ranked pathways, functions and networks by enrichment P value for significant MASLD genes from S-PrediXcan. |

For **independent analysis of supplied summary tables only**, see the [IPA guide](../ipa.md) and run `ipa --input PATHWAYS.tsv --out NEW`. This command neither runs QIAGEN software nor queries its knowledge base. It does not reproduce the original enrichment analyses.

The [previous edition](../catalog-20261225-r3/README.md), all 4,366 previous observation IDs and the 158 [supplementary citations](version-evidence.tsv) are unchanged. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 533 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify all six uses, supply the XML files identified in [review.json](review.json) as `P007.xml`, `P014.xml`, `P215.xml`, `P233.xml` and `P239.xml` in the directory passed to the last command.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r4
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r4 --sources XML_DIRECTORY
```
