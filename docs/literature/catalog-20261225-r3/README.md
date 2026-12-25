# Omics and GWAS catalog, 25 December 2026, revision 3

Search **4,366 reported uses** across **250 papers**, **3,952 distinct paper–tool pairs** and **1,049 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P014 --id pubchem --out pubchem-uses
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r2 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## P014 metabolite records

Two [reported uses](tool-uses.tsv#L4366) belong to the same paper and tool. The authors did not identify a PubChem release. The [source review](review.json) counts paragraphs in the XML `./body//p` sequence from one.

| Observation | Evidence | What the authors used PubChem for |
| --- | --- | --- |
| 4,365 | [Metabolomics analysis, paragraph 71](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/#Sec22) | Checked the reported compound name, formula and mass alongside other chemical databases. |
| 4,366 | [Analysis of exogenous metabolites, paragraph 78](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/#Sec25) | Consulted the Taxonomy section for possible metabolite sources, then applied separate manual checks. |

The [Java command](../pubchem.md) audits identities against supplied records. For optional public queries use `--reference live`. Use `--taxonomy true` to review source associations. **A database association does not establish fossil origin.** Verify the intended mass definition and tolerance. The command example uses monoisotopic mass and 5 ppm as analysis choices. The paper does not specify these settings.

The [previous edition](../catalog-20261225-r2/README.md), all 4,364 previous observation IDs and the 158 [supplementary citations](version-evidence.tsv) are unchanged. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 532 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify the original article, supply the XML identified in [review.json](review.json) as `P014.xml` in the directory passed to the last command.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r3
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r3 --sources XML_DIRECTORY
```
