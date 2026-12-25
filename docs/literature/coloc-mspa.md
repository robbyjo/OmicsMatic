# Detection-weighted colocalization and P097 replication

[P097](https://www.nature.com/articles/s41588-025-02413-w) used coloc for two different questions. The peptide analysis compared Tarkin and UKB-PPP. The replication analysis compared Tarkin and QMDiab at the protein level. Use the complete OmicsMatic JAR with Java 17 or later. The analysis runs locally in Java.

## Calculate peptide fractions

First run a [single-causal ABF batch](coloc-signals.md#run-abf-batches-with-java-alone) with one regional comparison for each analyzed peptide. Use the same group for all comparisons of a given protein and locus. Give each comparison a unique ID and distinguish charge, run and peptide identities where applicable. Review `comparisons.tsv` for missing or failed fits. Preserve the original roster of analyzed peptides separately.

```sh
java -jar omicsmatic.jar coloc-signals mspa --format signals --summary batch/signals.tsv --weights weights.tsv --out fractions
```

All text inputs are tab-separated, plain or gzip-compressed. Use the following literal headers in order. The two files must match by group and comparison with no duplicates or omissions. Rows may be in different orders.

| Option | Header or source |
| --- | --- |
| `--weights` | `group comparison detections` with positive integer sample counts for each peptide |
| `--format signals` | Complete `signals.tsv` from a [coloc ABF batch](coloc-signals.md), with both signal indices zero |
| `--format posterior` | `group comparison h0 h1 h2 h3 h4` with all five probabilities |
| `--format winners` | `group comparison winner` with a documented H0, H1, H2, H3 or H4 call |

For example, save the following two tables as `weights.tsv` and `calls.tsv`.

```tsv
group	comparison	detections
locus1	pepA	50
locus1	pepB	30
locus1	pepC	20
```

```tsv
group	comparison	winner
locus1	pepA	H1
locus1	pepB	H3
locus1	pepC	H4
```

```sh
java -jar omicsmatic.jar coloc-signals mspa --format winners --summary calls.tsv --weights weights.tsv --out example
```

The H3 fraction is 30/100, H4 is 20/100 and their union is 50/100. The 50 H1 detections remain in the denominator. `peptides.tsv` shows which hypothesis received each count. `scores.tsv` gives exact counts for H0–H4 and decimal fractions for H3, H4 and the union. Interpret the fractions as detection shares. A shared-variant posterior answers a different question.

The implementation compares all five probabilities as supplied decimals. Their sum must be within 1e-8 of one. A unique maximum wins even below a separate batch reporting threshold. Ties stop analysis because the paper gives no tie rule. Restore unrounded values or supply documented winners. Never feed in `maxima.tsv`, use an H4 cutoff to select the roster, or treat missing results as H0. The join cannot detect peptides omitted from both files. Do not mix multiple SuSiE signals per peptide. For partial H3/H4 pairs use the [reported probability review](coloc-reported.md).

## Check replication separately

```sh
java -jar omicsmatic.jar coloc-signals mspa --format posterior --summary posteriors.tsv --joint joint.tsv --out replication
```

Use `--joint` instead of `--weights` with columns `group comparison joint_p beta1 beta2`. Each row represents one regional protein comparison. Supply the joint P value for the strongest shared association and both effects aligned to the same allele. Check the shared variants in the study's ±1 Mb lead-variant window before fitting. This stage consumes those results and does not select variants or combine cohorts.

`replication.tsv` reports whether H4 wins and joint P is strictly below 5 × 10⁻⁸ / 1,980. A passing row with effects of the same nonzero sign is marked REPLICATED. A passing row with opposite or zero effects is marked CHECK_DIRECTION. Check allele alignment and any rounded zero P values before interpretation. This rule is distinct from the paper’s alternative proxy analysis.

## Verify the public tables

Obtain the original [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695657.1/41588_2025_2413_MOESM10_ESM.xlsx). The reader checks its SHA-256 against the [reference record](biostrings/P097-REFERENCES.json). Use the original file without opening and re-saving it.

```sh
java -jar omicsmatic.jar coloc-signals mspa --format p097 --summary 41588_2025_2413_MOESM10_ESM.xlsx --out published
```

- **Replication.** Table 2 gives 364 reported regional decisions. The Java check uses AV, CC, BE and BM for the winner, joint P and aligned effects. It matched 102 replications, 229 negative calls and 33 rows lacking joint evidence. Three unavailable rows still have a reported H1. One replicated row reports joint P as zero.
- **Denominator.** Match Table 10 B/E to Table 8 I/B by protein and variant. For scored rows, retain BJ counts at BP positions marked `*` or `-`. Exclude missing intervals marked `NA`. This is an inference from the public data. It matches BF for all 390 scored rows. The Table 10 coverage count BK differs from BF on 219 of them. The checker independently tests both confidence bounds in BN/BO.
- **Ordinary MSPA.** Across 7,571 eligible entries, 1,784,169 of 5,637,800 detections have an interval excluding zero. Dividing within each protein and locus reproduces the reported ordinary MSPA in AM. On Table 10 rows 13, 47, 84, 93, 137, 141, 178 and 337, the number of intervals excluding zero equals AN plus AP (support plus conflict). Using AN alone loses those conflicts. The ordinary score uses detection weights and both effect directions. Two rows have no usable scores, LAMA4 and GNAS. The latter has a noninteger count cell. Both remain UNAVAILABLE.
- **Coloc-MSPA.** Table 10 BI, BH and BG report H3, H4 and their union. Java verifies additivity and compatibility with integer counts at the inferred denominator. Among 224 rows with ordinary MSPA below 0.2, 205 have a union below 0.2. Only ITGA2 exceeds 0.8 for H3 and none exceeds 0.8 for H4. These match the [article results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695657/).

**The workbook omits individual peptide winners.** `published.tsv` distinguishes recalculated ordinary MSPA from reported coloc fractions. `counts.tsv` summarizes the population. `eligibility.tsv` preserves the original vector positions on scored rows, including missing intervals. `weights.tsv` exports the analyzed positions as `q<ST10 row>_p<one-based position>`. Match those positions to verified peptide-level results before computing new scores. The protein winner in BD cannot stand in for the peptide winners.

## Warnings and verification

Read `analysis-status.json` and `WARNINGS.md`. **Exit 3** means a required input is missing. Restore it or skip the dependent analysis. **Exit 2** means invalid input or a failed run. Check headers, matching IDs, version, posterior mass, ties and counts, then retry in a new directory. Never interpret a partial output as a completed score.

The [validation record](coloc-mspa/RESULTS.json) covers the workbook and a separate 100-comparison synthetic ABF test. To reproduce the checks use Python with openpyxl and Rscript. Obtain the unmodified [coloc 6.0.3 claudia.R](https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/R/claudia.R) with LF line endings. The checker verifies the source hash and calls its original `approx.bf.estimates` and `combine.abf` functions. This version is a numerical reference. The paper does not specify its coloc release.

```sh
python -B tools/literature/coloc_mspa/check.py --jar /path/to/omicsmatic.jar --source /path/to/claudia.R --book /path/to/41588_2025_2413_MOESM10_ESM.xlsx --out checks
```
