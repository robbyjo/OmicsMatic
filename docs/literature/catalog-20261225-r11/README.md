# Omics and GWAS catalog, 25 December 2026, revision 11

Search **4,400 reported uses** across **250 papers**, **3,975 distinct paper–tool pairs** and **1,060 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --id review-r-stats --search prop.test --out proportions
java -jar omicsmatic.jar omics-catalog search --paper P011 --id review-r-stats --release 4.3.2 --out junctions
java -jar omicsmatic.jar omics-catalog search --paper P075 --id pwr --out power
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r10 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Follow each action in the output. If an eligible licensed installation, input or dependency is unavailable, skip the affected analysis. Catalog search exports the [evidence](tool-uses.tsv) and [implementation status](implementation-status.tsv) without running the analyses.

## Proportion tests and sample-size planning

The [three new observations](tool-uses.tsv#L4399-L4401) cover two uses of R stats and one of pwr. The [Java guide](../proportion-power.md) explains which calculations `r-stats prop-test` and `pwr` support.

| Observation | Paper and Methods paragraph | Reported analysis |
| --- | --- | --- |
| 4,398 | [P011, paragraph 70](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645644/#Sec35) | A two-sided Pearson test with `prop.test` compared the fractions of junctions overlapping TA repeats in ecDNA and other focal amplifications. |
| 4,399 | [P036, paragraph 70](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190248/#Sec19) | The authors used two-sided `prop.test` to check for allelic imbalance. They summarized how often SNPs deviated from 0.5 or from the median across samples. |
| 4,400 | [P075, paragraph 83](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649568/#Sec31) | The authors used `pwr` with previous or pilot data to plan sample sizes in advance. |

**Preserve the reported function and version.** P011 gives 4.3.2 alongside `prop.test` in Methods. P036 describes a binomial test but names `prop.test`. Replacing it with the exact `binom.test` would change the calculation. The software fields in the [P011 form](https://pmc-oa-opendata.s3.amazonaws.com/PMC13645644.1/41586_2026_11048_MOESM2_ESM.pdf#page=1) and [P036 form](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190248.1/41586_2025_9792_MOESM2_ESM.pdf#page=1) add no release for this function. P036's version remains blank.

**P075 leaves the power calculation underspecified.** The [software field on page 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649568.1/41588_2026_2776_MOESM2_ESM.pdf#page=2) confirms the package. The [sample-size field continuing on page 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649568.1/41588_2026_2776_MOESM2_ESM.pdf#page=3) identifies mouse experiments. Neither the paper nor the form specifies a function, package version, effect size or target power for this calculation. Supply those design assumptions before running a new analysis. The form corroborates observation 4,400 without adding a second use or a [release citation](version-evidence.tsv).

## Verify the edition

The [review](review.json) records the preceding edition, source URLs, filenames and SHA-256 hashes. Save the three public XML files and three reporting forms under their recorded filenames in one directory. Run this command from the project root.

```sh
python -B tools/literature/roll_catalog.py --edition 20261225-r11 --sources SOURCES
```

The audit verifies all six hashes and checks the Methods text at each one-based body paragraph. Inspect page 1 of the P011 and P036 forms and pages 2 and 3 of the P075 form visually. Omitting `--sources` verifies only the catalog tables. The [previous edition](../catalog-20261225-r10/README.md) remains available.
