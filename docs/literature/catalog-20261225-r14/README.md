# Omics and GWAS catalog, 25 December 2026, revision 14

Search **4,407 reported uses** across **250 papers**, **3,981 distinct paper–tool pairs** and **1,064 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations across 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Skip an analysis when a required license, input, runtime or permitted installation is unavailable. See the [evidence](tool-uses.tsv) and [implementation status](implementation-status.tsv) for the scope of each operation. Catalog searches do not run the analyses.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P051 --id review-mass --release 7.3.61 --out density
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r13 --out previous
```

## Two density displays in P051

The [P051 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) report MASS version `7.3.61`. Both [new observations](tool-uses.tsv#L4407-L4408) use the same tool in one paper. MASS now appears in six observations across four papers. The [167 supplementary citations](version-evidence.tsv) are unchanged. The primary text supplies both version statements directly.

| Profile | Reported use | Interpretation |
|---|---|---|
| `display` | Body paragraphs 91–92 describe two-dimensional density on a 100 × 100 grid and a q15 display covering approximately 85% of each group. | The figure selection does not determine study inclusion. Analyses retained the complete groups. The treatment of ties at q15 is unspecified. |
| `core` | Body paragraph 117 describes per-hub `kde2d` density on UMAP coordinates with 100 grid points per axis. | Select only points with density strictly above the 80th percentile for that hub. Points at the threshold are excluded. |

**Both profiles require an explicit assignment rule.** The paper does not establish how grid values were assigned to points. The [MASS density guide](../mass-kde2d.md) explains the available options. The following examples illustrate different settings. Neither assignment is attributed to the authors.

```sh
java -jar omicsmatic.jar mass-kde2d --input points.tsv --out display --x X --y Y --group hub --profile display --assign nearest
java -jar omicsmatic.jar mass-kde2d --input points.tsv --out core --x X --y Y --group hub --profile core --assign bilinear
```

## Verify the edition

The [review](review.json) pins the [preceding edition](../catalog-20261225-r13/README.md) and the [P051 article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/PMC12823425.1.xml). Save the XML as `SOURCES/P051.xml` and run from the repository root.

```sh
python -B tools/literature/roll_catalog.py --edition 20261225-r14 --sources SOURCES
```

The verifier checks the file hash, the three numbered paragraphs and the two distinct display rules. Omitting `--sources` checks only the catalog tables.
