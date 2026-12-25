# Omics and GWAS catalog, 25 December 2026, revision 10

Search **4,397 reported uses** across **250 papers**, **3,972 distinct paper–tool pairs** and **1,059 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --id paralleldist --out distances
java -jar omicsmatic.jar omics-catalog search --paper P054 --tool parallelDist --release 0.2.6 --out communities
java -jar omicsmatic.jar omics-catalog search --paper P156 --search Euclidean --out molecules
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r9 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Follow each action in the output. If an eligible licensed installation, input or dependency is unavailable, skip the affected analysis. Catalog search exports the [evidence](tool-uses.tsv) and [implementation status](implementation-status.tsv) without running the analyses.

## Four uses of parallelDist

The [new observations](tool-uses.tsv#L4395-L4398) distinguish distance calculations by input and downstream analysis. See the [Java distance guide](../parallel-dist.md) for supported methods. Apply preprocessing once and check matrix orientation before running the command. Ordination, spatial modeling and clustering are separate operations.

| Observation | Paper and Methods paragraph | Role of `parDist` |
| --- | --- | --- |
| 4,394 | [P054, paragraph 69](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Sec26) | Bray–Curtis dissimilarities on Hellinger-transformed genus profiles for spatial thinning and distance decay. |
| 4,395 | [P054, paragraph 77](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Sec29) | Jaccard dissimilarities for eukaryotic beta diversity from 18S data. |
| 4,396 | [P054, paragraph 92](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Sec36) | Bray–Curtis dissimilarities on Hellinger-transformed nitrifier abundances before principal coordinates analysis. |
| 4,397 | [P156, paragraph 52](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447113/#Sec21) | Euclidean distances between molecular methylation profiles after a 40-bp sliding average and before k-medoids clustering. |

**Use 0.2.6 as the reported P054 package version.** All three Methods paragraphs agree with the [P054 reporting form, page 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823411.1/41586_2025_9794_MOESM2_ESM.pdf#page=1). Reference 109 cites an older version, 0.2.4. The [version evidence](version-evidence.tsv#L162-L164) links the reporting form to three existing observations without increasing the observation count. P156 gives the R runtime in its [reporting form, page 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447113.1/41588_2026_2703_MOESM2_ESM.pdf#page=1). Its parallelDist version remains unspecified.

## Verify the edition

The [review](review.json) pins the preceding edition, article XML files and reporting forms with SHA-256. Place the public downloads in one directory using the recorded filenames and run the following from the project root.

```sh
python -B tools/literature/roll_catalog.py --edition 20261225-r10 --sources SOURCES
```

The audit checks all four files and matches each operation to its one-based body paragraph. Inspect the software fields on page 1 of each form visually. Omitting `--sources` checks the catalog tables without verifying the original files. The [previous catalog](../catalog-20261225-r9/README.md) remains available.
