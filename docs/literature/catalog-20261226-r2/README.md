# Omics and GWAS catalog, 26 December 2026, revision 2

Search **4,409 reported uses** across **250 papers**, **3,983 paper–tool pairs** and **1,066 tool labels**. The [paper list](papers.tsv) covers 26 December 2023 through 26 December 2026 and includes 102 papers in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

**Check `skipped.tsv` and `WARNINGS.md` first.** Eighteen labels affect 62 observations across 51 papers. Nine lack an implementation, six require review and three Cell Ranger labels are excluded. Skip an analysis when a required license, input, runtime or permitted installation is unavailable.

[Implementation status](implementation-status.tsv) records at least one tested operation for 955 labels, including 549 native subsets and 406 upstream adapters. These cover 4,100 observations and 3,699 paper–tool pairs. Check each command’s scope before using it. Catalog search does not execute analyses.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P054 --id review-medaka --out model
java -jar omicsmatic.jar omics-catalog search --snapshot 20261226 --out previous
```

## medaka in P054

[P054](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Par54) names the model `r941_min_sup_g507`. [Check the model archive](../medaka.md) with the native Java command. **The authors’ medaka version is unknown.** Their modified longread_umi pipeline remains skipped.

Only the model-supply role changed from the [previous edition](../catalog-20261226/README.md). The [reported uses](tool-uses.tsv), publication dates and [167 version citations](version-evidence.tsv) remain unchanged. See [catalog methods](../catalog-methods.md) for reviewed operations and [toolbox handover](../toolbox-handover.md) for command guides.
