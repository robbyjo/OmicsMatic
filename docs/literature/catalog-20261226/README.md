# Omics and GWAS catalog, 26 December 2026

Search **4,409 reported uses** across **250 papers**, **3,983 paper–tool pairs** and **1,066 tool labels**. The [paper list](papers.tsv) covers 26 December 2023 through 26 December 2026 and includes 102 papers in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

**Check `skipped.tsv` and `WARNINGS.md` first.** Nineteen labels affect 63 observations across 51 papers. Nine lack an implementation, seven require review and three Cell Ranger labels are excluded. Skip an analysis when a required license, input, runtime or permitted installation is unavailable.

[Implementation status](implementation-status.tsv) records at least one tested operation for 954 labels, including 548 native subsets and 406 upstream adapters. These cover 4,099 observations and 3,698 paper–tool pairs. Check each command’s scope before using it. Catalog search does not execute analyses.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P110 --id review-rerio --out model
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r16 --out previous
```

## Rerio in P110

[P110](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695648/) used an all-context model with Guppy for R9.4.1 reads. [Verify the model](../rerio.md) with the new Java command. **Guppy execution remains skipped.** Do not infer base-calling compatibility from a successful model check.

Only Rerio’s model-supply status changed from the [previous edition](../catalog-20261225-r16/README.md). The paper list, [use descriptions](tool-uses.tsv) and [167 version citations](version-evidence.tsv) are unchanged. See [catalog methods](../catalog-methods.md) for the reviewed operations and [handover](../toolbox-handover.md) for command guides.
