# Omics and GWAS catalog, 24 December 2026, revision 2

Search **4,362 reported uses** across **250 papers**, **3,949 distinct paper–tool pairs** and **1,046 tool labels**. The publication window runs from 24 December 2023 through 24 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper R021 --id scanpy --out scores
java -jar omicsmatic.jar omics-catalog search --paper P250 --out milton
java -jar omicsmatic.jar omics-catalog search --snapshot 20261224 --out original
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the reason and action for each skip. Use a personally licensed, eligible installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## Five additional observations

Rows are one-based data rows in [tool-uses.tsv](tool-uses.tsv). Paragraph numbers count XML `./body//p` elements from one. Each citation links to the article. [review.json](review.json) pins the XML file, digest and location.

| Row | Source | Reported operation | What to verify before reuse |
| --- | --- | --- | --- |
| 4358 | [R021, CellHint label harmonization](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) | Scanpy produced continuous S and G2M scores for scVI integration. | Confirm gene sets and scoring choices. The article does not specify the helper. See [Java scoring](../scanpy-score.md). |
| 4359 | [R043, cell clustering](https://pmc.ncbi.nlm.nih.gov/articles/PMC13441992/) | Initial Leiden resolution was 0.03. Each lineage was then evaluated from 0.1 to 1.5 with quality and reproducibility checks. | Reconstruct the lineage graphs and selection criteria. A resolution sweep alone cannot reproduce them. |
| 4360 | [R045, snRNA-seq processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) | Leiden used a 100-neighbor graph after Harmony. Marker review led to cluster exclusions and another fit. | Check the graph and resolution. The paper leaves the backend and resolution unspecified. See [Leiden examples](../scanpy-leiden.md). |
| 4361 | [P250, Fig. 4e](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/#Fig4) | t-SNE projected ICD-10 codes using MILTON feature-importance scores. | Supply disease-by-feature scores and select embedding parameters explicitly. |
| 4362 | [P250, Fig. 4e](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/#Fig4) | Louvain cluster membership determined point colors. | Obtain the clustering graph separately. The figure does not establish the input graph or resolution. See [graph workflows](../../community-clustering.md). |

The nested P250 caption counts once for each operation. None of the five uses pins a release of the named tool. R043 reports a Scanpy release, which does not establish a Leiden library release. The [original edition](../catalog-20261224/README.md), its first 4,357 observation IDs and all 158 [supplementary citations](version-evidence.tsv) remain available. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) retains the original label classifications. It covers 530 tested Java subsets and 403 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

From the repository root, run the following commands to reproduce the tables and tests. For the last command, place the four public XML files listed in [review.json](review.json) in a temporary directory using their `source_file` names.

```sh
python tools/literature/roll_catalog.py --edition 20261224-r2
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261224-r2 --sources XML_DIRECTORY
```
