# Compare diploid genotype frequencies and ranked signature groups

**Keep the two denominators separate.** A heterozygote and a homozygote each count as one carrier. A homozygote contributes two deletion alleles. The three-genotype test compares the entire distribution. Collapsing the classes changes the question and the P value.

The [P042 Nature paper, Figure 2g–i](https://www.nature.com/articles/s41586-025-09812-3) compares germline APOBEC3A/3B deletion status across populations and groups cases by tumour mutational signatures. The [authors’ R code](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_2/APOBEC3A3B_germline_deletion.R) supplies the grouping and plotting logic. The [catalog supplement](genotype-comparison/RESULTS.json) records the software uses, input versions, checksums and comparisons. The Java operation runs locally with existing data. Keep individual records and manifests private.

## Check the published counts

Save the original [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx) as `st12.xlsx`. The pinned mode checks its SHA-256 before using the published comparators. It reads ID, PAM50 and deletion status in rows 5–1368 of ST12 and writes aggregate results only.

```sh
java -jar omicsmatic.jar study-stats genotype-compare --source p042 --input st12.xlsx --out published --no-config --no-log
```

| Cohort | Wild type | Heterozygotes | Homozygotes | Carrier fraction | Deletion allele frequency |
| --- | ---: | ---: | ---: | ---: | ---: |
| CUBRICS, ST12 | 628 | 605 | 131 | 736 / 1,364 | 867 / 2,728 |
| Korean reference, Figure 2g | 810 | 694 | 150 | 844 / 1,654 | 994 / 3,308 |
| European breast cancer cases, Figure 2g | 781 | 128 | 14 | 142 / 923 | 156 / 1,846 |

CUBRICS has a carrier fraction of **53.96%** and an allele frequency of **31.78%**. The unadjusted 2 × 3 Pearson test against the Korean reference gives χ² = 2.57487 with two degrees of freedom and P = 0.275977, matching the paper’s 0.276. The European comparison gives P ≈ 1.36 × 10⁻⁷⁶. Both cohorts in that second comparison contain people with breast cancer. Neither comparison establishes individual disease risk.

The `pam50.tsv` summary keeps the literal NA group of 155 people in the totals. Omitting those rows would leave 549 wild type, 539 heterozygotes and 121 homozygotes. Subtype availability alone does not establish eligibility for an expression analysis.

**The top-30 result is reconstructed.** The text reports 10% wild type in the top 30. That implies three wild type and 27 carriers, leaving 625 and 709 in the remainder. The two-sided Fisher probability is about 0.000025847. The paper reports P < 0.001. No individual ranks are recovered from this percentage.

## Supply other cohorts

Use UTF-8 tab-separated counts. Cohort labels must be unique and start with a letter, digit or underscore. Use independent diploid subjects and the same deletion definition in every cohort. The following `study.tsv` reproduces the aggregate inputs.

```tsv
cohort	wt	hetero	homo
CUBRICS	628	605	131
Korean_reference	810	694	150
European_cases	781	128	14
```

```sh
java -jar omicsmatic.jar study-stats genotype-compare --source counts --input study.tsv --index CUBRICS --top-wt 3 --top-carriers 27 --out top0 --no-config --no-log
```

Each comparison uses the named index cohort and one other cohort. Omit both top counts unless they describe a subset of the index. Counts are nonnegative integers with at most 2,147,483,647 individuals per cohort. The Java command reports fractions on a zero-to-one scale and applies no multiple-testing correction.

## Rank matched cases

Use the [authors’ genotype example](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data/df_apobec.tsv) to check group counts.

```sh
java -jar omicsmatic.jar study-stats genotype-compare --source signatures --input df_apobec.tsv --out example --no-config --no-log
```

The five examples in each group contain no homozygotes. The command reports ZERO_MARGIN for the Pearson test. **Do not combine this file with the public [signature example](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data/df_sig_snv_proportion.tsv).** No case IDs overlap. Obtain matched files for a real ranking or use the verifier’s simulated files below.

```sh
java -jar omicsmatic.jar study-stats genotype-compare --source signatures --input calls.tsv --scores scores.tsv --bin-size 30 --out ranking --no-config --no-log
```

* `calls.tsv` requires `tumor_id` and `gdel`. Use exactly `wt`, `hetero` or `homo`. Omit `normal_control` for cases only. Otherwise specify TRUE for controls and FALSE for cases. A table containing controls needs a unique `patient_id` per row. Controls can lack a tumour ID. Each case needs a unique tumour ID.
* `scores.tsv` requires `tumor_id`, `v3_2` and `v3_13`. Provide one row per case with percentage contributions that sum to at most 100. Exclude controls. Use fitted SBS2 and SBS13 contributions in the same units. Signature fitting and variant calling are upstream steps.
* Rows are ranked by descending sum of the two scores. Ties retain the order of the score file. Check `tie_at_end` before interpreting a group boundary. The last bin retains all remaining cases. With fewer cases than the requested bin size, the Java command reports one partial bin and skips enrichment. This explicitly handles a short-input edge case in the authors’ R sequence expression.

## Interpret the outputs

| File | What to check |
| --- | --- |
| `frequencies.tsv` and `frequencies.svg` | Counts and proportional bars by cohort. Use the TSV for full labels. |
| `comparisons.tsv` and `cells.tsv` | Observed and expected counts, χ², degrees of freedom, upper-tail P and its natural logarithm. For numerical underflow use `log_p`. |
| `bins.tsv` and `bins.svg` | Rank ranges, score boundaries and genotype proportions when scores are supplied. |
| `enrichment.tsv` | Two-sided Fisher test of wild type versus carrier in the first group versus the remainder. Check whether the source is matched scores, supplied counts or a reconstructed percentage. |

Read `WARNINGS.md` and `analysis-status.json`. **SKIP3** requires restoring a missing file. **FAIL2** requires correcting the inputs and retrying in a fresh directory. Invalid joins publish no partial tables. **SPARSE** flags expected counts below five. Consider `study-stats fisher-table` for an exact test of the full table. **ZERO_MARGIN** leaves an undefined comparison unreported. Keep all three genotype categories when checking Figure 2g.

The [Figure 2h caption](https://www.nature.com/articles/s41586-025-09812-3#Fig2) specifies a two-sided Student’s t-test. The plotting code calls `geom_signif` without specifying a test, whose [documented default](https://const-ae.github.io/ggsignif/reference/stat_signif.html) is Wilcoxon. The text pools carriers while the code specifies adjacent genotype pairs. Recover the actual test settings, mutation burdens and context ratios before attempting that panel. This operation does not run CancerVision.

## Reproduce the checks

The [verifier](../../tools/literature/genotype_comparison/verify.py) uses Python 3.10 or later, base R, Java and access to the five pinned public sources. It checks the source files without running downloaded code. It compares the workbook independently, checks numerical output against [base R](../../tools/literature/genotype_comparison/reference.R) and checks each bar width against the counts. It recreates `study.tsv`, `calls.tsv` and `scores.tsv` in the verification directory. The 1,364 ranked records are simulated with the published genotype totals. Individual assignments and scores are synthetic.

```sh
python -B tools/literature/genotype_comparison/verify.py --jar omicsmatic.jar --out verification
```
