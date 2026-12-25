# How many genes would a smaller cohort recover?

`study-stats homlof-discovery` estimates how many distinct genes would have at least one, two or ten carriers in a uniform sample drawn without replacement. Supply precomputed carrier counts, a roster with carrier pairs, or the original R044 workbook. The calculation runs offline in Java. No external runtime is needed for analysis.

**Check `analysis-status.json` and `WARNINGS.md` before using the tables.** A missing input returns exit 3 (`SKIP3`). Restore it and use a new output directory. A mismatched workbook checksum, duplicate key, unknown sample, impossible count or incompatible option returns exit 2 (`FAIL2`). Correct the indicated file or options and retry. Neither condition publishes partial tables. A successful run can still flag an oversized target and withhold that comparison.

## Published aggregate counts

The [Pakistan Genome Resource study, R044](https://doi.org/10.1038/s41586-026-10667-5) compares homozygous loss-of-function (homLoF) gene discovery with gnomAD v4.1.0. Download the [original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13489957.1/41586_2026_10667_MOESM3_ESM.xlsx) unchanged. The R044 profile checks SHA-256 `8c9dbc6a4c31d754c30425b28b61bee89f21c6c42b766c98559640391ddfe26b` before parsing it.

```sh
java -jar omicsmatic.jar study-stats homlof-discovery --profile r044 --input 41586_2026_10667_MOESM3_ESM.xlsx --out pgr
```

The reader joins Tables S7 and S8 by Ensembl v107 gene ID. It counts the individuals reported per gene in S7 column C. S8 supplies the population sizes and indicates whether each gene was seen in each population. `populations.tsv` includes the genes observed in each population and those observed exclusively there. The manifest records comparisons against the published totals, including the count exclusive to PGR when South Asian gnomAD participants are omitted.

* S7 contains 6,476 distinct genes in 173,303 participants. Of those genes, 2,397 have a single carrier. The 43,052 gene–person counts can overlap across genes.
* S8 reports 7,954 genes across the union, 2,298 exclusive to PGR and 3,323 exclusive to PGR when compared with the non-South Asian gnomAD groups.
* Nine gnomAD group sizes fit within PGR. The non-Finnish European group (NFE) has 590,031 people. `TOO_LARGE` preserves its observation and leaves the matched estimate unavailable.

**Limits of the study comparison.** The [subsampling methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13489957/) describe 10,000 draws per matched comparison and 25 draws per curve size. The public tables support exact expectations for carrier thresholds. They omit which participants carry multiple genes and cannot recover the authors’ random draws or sampling SD. We interpret thresholds as distinct people carrying a gene and make that choice explicit because the article also describes thresholds in terms of variants. PGR and gnomAD had different individual-level filtering. Compare these counts descriptively. This command does not call variants, assign functional consequences, predict clinical effects, or estimate discoveries beyond the observed cohort.

## Your own tables

Use UTF-8 tab-separated files with a unique header row. Use consistent identifiers across files. Supply a new output directory for each run.

| Input | Required columns | Meaning |
| --- | --- | --- |
| Counts | `gene`, `carriers` | One row per gene. Use a distinct-person count from zero through the full population. |
| Roster | `sample`, `group` | One row per person including all noncarriers. A single common group is fine for a curve. |
| Carrier pairs | `sample`, `gene` | One row per distinct carrier and gene. A header alone is valid if no one carries any gene. |
| Optional targets | `population`, `participants`, `observed` | Unique external population name, positive sample size, observed number of distinct genes with at least one carrier. |

```sh
java -jar omicsmatic.jar study-stats homlof-discovery --profile counts --input counts.tsv --population 5000 --step 100 --targets targets.tsv --out counts-run
java -jar omicsmatic.jar study-stats homlof-discovery --profile participants --input roster.tsv --carriers pairs.tsv --compare-groups true --replicates 25 --match-replicates 10000 --seed 1 --out roster-run
```

`--targets` also works with `participants`. External comparisons use the full reference roster. Enable `--compare-groups true` to compare each roster group with a same-sized draw from its complement. Keep target and roster group names distinct. Group comparisons default to off. Only the participant profile takes simulation options. Each replicate count must be at least two. The defaults appear in the example. Use a stable row order and seed for replay. Only supply records you are authorized to process. Group labels and input paths can appear in output metadata.

## Read the results

`curve.tsv` contains zero, steps of 100 people by default, and the full population exactly once. Increase `--step` for very large populations. For each gene with **c** carriers among **N** participants, the carrier count in a sample of **m** follows a hypergeometric distribution. For threshold **k**, the expected number of genes is the sum of the probabilities of observing at least **k** carriers. This identity requires no independence between genes. The implementation groups equal carrier counts and uses compensated summation.

`comparisons.tsv` is produced when targets or group comparisons are requested. It gives observed discoveries in the target, the available reference pool and the expected discoveries at the target size for threshold one. A requested sample larger than its pool is skipped without extrapolation. Read the `reference` and `status` columns.

* `expected` is the analytical mean. For aggregate inputs, `mean` and `sd` are `NA` and `replicates` is zero.
* With a roster, `mean` and `sd` summarize simulated counts across draws. SD uses divisor **replicates − 1**. It measures variation across samples. It is not a standard error of the simulated mean.
* Each replicate uses a Fisher–Yates permutation prefix. Different sizes within that replicate share prefixes, so their estimates are correlated. The curve, external comparisons and group comparisons use separate random streams.

## Independent checks

[Verification results](homlof-discovery.json) include the study inputs, both package hashes, curve and comparison errors, and a generated 11-person roster with 2,048 possible subsets. The [verifier](../../tools/literature/homlof/verify_discovery.py) requires Python 3.10 or later with openpyxl and Rscript on PATH. It reads the workbook independently, uses [R phyper](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Hypergeometric.html) for every estimate, enumerates the small roster and checks seed replay, missing files and modified input. These dependencies are needed only to reproduce the software checks.

```sh
python tools/literature/homlof/verify_discovery.py --jar omicsmatic.jar --input 41586_2026_10667_MOESM3_ESM.xlsx --out verification
```
