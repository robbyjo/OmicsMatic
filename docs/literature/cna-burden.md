# Summarize copy-number burden without duplicating patients

Use `gatk-tools --method cna-burden` for an existing event ledger, the R006 workbook or a cohort of GATK copy-ratio segments. The native Java workflow writes aggregate tables. It does not require a licensed Churchill runtime.

**Resolve the R006 group discrepancies before interpreting comparisons.** The [AML study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) and its [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) give conflicting denominators. This command preserves the labels from Supplementary Table 5. It never infers group membership from event counts or changes labels to fit Table 1.

| Population | Main Table 1 | Results text | Supplementary tables |
| --- | ---: | ---: | ---: |
| Favorable | 41 | — | 21 in Table 5 |
| Intermediate | 22 | — | 57 in Table 5 |
| Adverse | 37 | — | 22 in Table 5 |
| Cytogenetically normal AML | 38 | 39 | 37 in Table 6 |

All 37 Table 6 entries match patients in Table 5 by ID and count. All 37 have the Intermediate label in Table 5, exceeding the Intermediate total in main Table 1. Confirm the classification and selection with the authors before drawing conclusions.

## Reproduce the checks

Use Java 17+ and a JAR built from this revision. Only the independent verification script needs Python 3.11+ and base R with Rscript. The script checks digests, reads the published tables independently, exercises all three inputs and recomputes the exploratory tests. Use fresh paths and keep the example directory private because it includes the original public workbook with sample identifiers. Omit `--examples` to avoid retaining inputs after verification. For offline verification add `--refs DIR` containing the pinned R006.xml, R006.xlsx and control.seg.

```sh
python -B tools/literature/gatk_cn/verify_burden.py --jar omicsmatic.jar --examples data --out comparison.json
java -jar omicsmatic.jar gatk-tools --method cna-burden --workbook data/R006.xlsx --compare true --out study
java -jar omicsmatic.jar gatk-tools --method cna-burden --counts data/counts.tsv --details data/details.tsv --out example
java -jar omicsmatic.jar gatk-tools --method cna-burden --segments data/manifest.tsv --out segments
```

## Choose one input

1. **Workbook.** Use the original XLSX with sheets `supp table 5` and `supp table 6`, including the title and column labels. Keep the values and IDs unchanged. Formulas, duplicate IDs, incomplete records and extra data cells fail validation. The manifest records whether the workbook matches the pinned bytes.
2. **Count tables.** Use a tab-separated `--counts` file with columns `sample`, `group`, `count` in order, one row per sample including zero counts. The optional `--details` file needs `sample`, `events`, `count` in order, one row per annotated sample. Use nonnegative integers and exact sample IDs. Avoid the reserved group labels ALL and NA. An event string can be `chr 1: loss, -1 copy, chr X: CN-LOH, chr 2: gain, +1 copy`. Use chromosomes 1–22, X or Y and the literal `cytogenetically normal` for a detailed zero. Event lists must agree with both count fields. Omit a detail row when annotation is unavailable.
3. **Segment manifest.** Use a tab-separated `--segments` file with `sample`, `group`, `path`. Each path points to a GATK `.cr.seg` file and can be relative to the manifest. The sample must match the read-group SM value. Supply the same sequence dictionary and comparable callable regions for every sample. The [existing segment caller](gatk-copy-number.md) uses inclusive lengths, the neutral range 0.9–1.1 and trimming and calling Z thresholds of 2. A gain or loss counts once per supported segment. Adjacent segments stay separate. Relative copy-ratio calls cannot establish copy-neutral loss of heterozygosity (CN-LOH).

## Read the outputs and warnings

**Read WARNINGS.md and analysis-status.json first.** On SKIP3 restore missing files or skip this analysis. On FAIL2 correct the named records, sample assignments, options, dictionary or baseline and retry with a fresh output directory. An undefined baseline withholds the cohort result. Review ZERO_SPREAD warnings and excluded segments without copy points. The small [GATK control](https://github.com/broadinstitute/gatk/blob/4.1.9.0/src/test/resources/org/broadinstitute/hellbender/tools/copynumber/call-copy-ratio-segments-segments.seg) intentionally has zero spread. Protect all small cells and keep file paths and manifests private.

- **burden.tsv** describes all samples and each group. The detail rows are overlapping subsets. Prevalence uses patients with at least one event divided by the corresponding population. Over the full workbook 48 of 100 patients had 145 events. Eight of 37 detailed patients had 15 events. The remaining 63 patients account for 130 events without chromosome detail.
- **distribution.tsv** counts patients at every observed burden, including observed zeros.
- **classes.tsv** and **chromosomes.tsv** report observed event classes and distinct affected patients within the detailed samples only. Seven losses affected four patients, seven CN-LOH events affected six, and one gain affected one. A patient can appear in several classes. Do not sum these patient counts.
- **comparisons.tsv** is optional with `--compare true`. It uses only the full cohort, grouped by the supplied labels. The paper describes Fisher and Wilcoxon tests for clinical comparisons in general. The following CNA tests are additional exploratory analyses. They cannot reproduce a study-specific group association without confirmed labels.

The prevalence test uses two-sided fixed-margin Fisher probabilities for any event versus none. The global burden test reports tie-corrected Kruskal–Wallis H. Pairwise burden tests report the first group's rank-sum U and a two-sided normal approximation with tie and continuity corrections. Group labels are ordered lexicographically. Holm adjustment applies separately to defined pairs for each endpoint. Global P values remain unadjusted. Review NA results for constant outcomes, insufficient groups, exact-test limits or numerical warnings.

Churchill execution, matched exome processing and the study's unpublished LOH decision rules remain unverified. The [verification script](../../tools/literature/gatk_cn/verify_burden.py) checks these aggregate calculations and source discrepancies only.
