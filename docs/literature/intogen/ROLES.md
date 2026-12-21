# Review dNdScv estimates in Java

Use `intogen roles` for the signed distance and manual review in [P042](https://www.nature.com/articles/s41586-025-09812-3). Use `intogen p111-selection` to compare the count rules in [P111](https://www.nature.com/articles/s41588-026-02738-0). Both operate on exported statistics. Neither fits a dNdScv model.

**Read WARNINGS.md before interpretation.** Exit 3 (SKIP3) means an input is unavailable. Supply the missing file or skip that analysis. Exit 2 (FAIL2) means you need to correct the inputs or options. Retry in a fresh output directory. Failed table checks discard incomplete results. A successful command can still report missing evidence. Check `analysis-status.json` and the warnings.

## Review candidates

Save the following tab-separated examples as `ratios.tsv`, `combined.tsv` and `review.tsv`, respectively. Files can be plain text or gzip. Use one row per exact, case-sensitive symbol in each file.

```tsv
gene_name	wmis_cv	wnon_cv	n_mis	n_non
A	3	1	4	2
B	1.05	1	2	2
C	1	2	1	5
```

```tsv
SYMBOL	QVALUE_stouffer_w
A	0.02
B	0.08
C	0.10
```

```tsv
SYMBOL	decision	reason
A	KEEP	Reviewed supporting evidence
B	EXCLUDE	Direction unresolved
```

Run the first command to inspect all estimates. Add the review file only after checking the underlying evidence.

```sh
java -jar omicsmatic.jar intogen roles --dndscv ratios.tsv --combined combined.tsv --out candidates
java -jar omicsmatic.jar intogen roles --dndscv ratios.tsv --combined combined.tsv --review review.tsv --out reviewed
```

In `roles.tsv`, A and B pass the strict final combined q cutoff of 0.10. C fails at equality. Only A enters the reviewed `retained.tsv`. A header alone means there were no explicit keeps.

* The signed distance is `(wmis_cv - wnon_cv) / sqrt(2)`. The paper assigns oncogene above 0.1 and tumour suppressor below 0.1. Exactly 0.1 is unspecified. Comparisons use unrounded double precision. Review `direction_conflict=true` for distances in [0, 0.1), including ties at zero. The literal label there lacks the excess of nonsense over missense described by the authors.
* `intogen_role` is the separate v2023 tier classifier. It adjusts estimates without supporting events and has an ambiguity interval. Supply both count columns or omit both. Without usable counts this field is NA. See the [existing IntOGen record](PAPERS.md).
* You can supply only the ratios to check arithmetic. Alternatively, put the ratio columns in the combined table and omit `--dndscv`. Unmatched symbols remain visible, combined rows first. A gene-level `qglobal_cv` never establishes combined significance.
* A missing or nonfinite estimate leaves the role unavailable. Supply finite ratios to resolve it. A missing combined q leaves significance unresolved. Review decisions require a passing final combined q and a reason. KEEP also requires a resolved paper role. The program never infers exclusions from examples in the article.

## Compare count rules across groups

Save this example as `groups.tsv`. Supply at least two groups with unique group and gene pairs, integer counts and no commas in group names.

```tsv
group	gene_name	n_syn	n_mis	n_non	n_spl	n_ind	qglobal_cv
First	A	0	7	0	1	3	0.001
Second	A	1	5	1	0	0	0.004
First	B	1	6	0	0	0	0.01
Second	B	1	6	0	0	0	NA
```

```sh
java -jar omicsmatic.jar intogen p111-selection --dndscv groups.tsv --out screen
```

First check `qglobal_cv < 0.01`. If there are no synonymous events, apply the additional count filter. P111 states both an inclusive minimum of eight and an exclusion through eight. The four columns in `selection.tsv` expose both interpretations and the impact of including indels.

| Count | At least 8 | More than 8 |
| --- | --- | --- |
| n_mis + n_non + n_spl | subs_ge8 | subs_gt8 |
| Same sum plus n_ind | all_ge8 | all_gt8 |

`patterns.tsv` reports ALL, ONE, SOME or NONE for each gene and rule. A passes both groups except under subs_gt8, where only Second passes. B is INCOMPLETE. Check `unknown_groups` for absent rows and unavailable q-values. Only observed group names define the comparison, so check that every intended group is present. Verify effect direction separately before interpreting positive selection.

## What was checked

**P042 cohort replication remains pending.** The [authors' plotting code](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_1/oncoprint.R#L7) refers to local data. Obtain the original estimates, final combined q-values and review records before comparing the original retained set. The software check covers four archived dNdScv control runs (300 rows), six numerical boundary cases, missing input and duplicate identifiers.

**P111 uses the [published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649571.1/41588_2026_2738_MOESM4_ESM.xlsx).** Tables 9–13 cover CROSS, ECX, EOX, FLOT and NT in that order. All 1,615 rows were checked against independent calculations for 6,460 eligibility decisions and 1,292 gene-by-rule patterns. The 61 rows below the q cutoff yield 60 eligible rows under three rules and 59 under subs_gt8. EOX EEF1A1 (Table 11 row 7) is the only change, with eight substitutions including splice and three indels. EOX RPL22 fails all four count rules.

* All four interpretations match all 55 displayed cells in the [Figure 2a shading](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649571.1/41588_2026_2738_Fig2_HTML.webp), transcribed manually. The ticks show a separate clustering statistic. PTEN also passes in NT alone (Table 13 row 17, one synonymous event and q about 0.00695). The figure omits PTEN. NT means no treatment. Confirm the display rule before claiming an exact gene list.
* Table 7 has 324 panel labels. The 323 results labels omit MALAT1 and NEAT1 and split CDKN2A into two transcripts. The 3,601 synonymous counts in Tables 9–13 differ from the 3,669 in the discussion. This difference is unresolved.
* The same P111 rows test the P042 arithmetic on independent inputs. The 222 direction conflicts illustrate why the two classifiers must be distinguished. These checks establish no P042 cohort roles or P111 driver assignments.

## Reproduce the checks

From the repository root, use Python 3.11 or newer and substitute paths for JAVA and JAR. Use new output directories. The first script uses [archived software controls](../dndscv-workflow-development/controls.zip). For the second, place the workbook and the [P042](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/PMC12851938.1.xml) and [P111](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649571.1/PMC13649571.1.xml) full texts under refs as `41588_2026_2738_MOESM4_ESM.xlsx`, `P042.xml` and `P111.xml`. The [study script](../../../tools/literature/intogen/study_roles.py) checks source sizes and hashes before reading the inputs.

```sh
python tools/literature/intogen/verify_roles.py --java JAVA --jar JAR --work controls
python tools/literature/intogen/study_roles.py --java JAVA --jar JAR --refs refs --work study
```

Read `controls/comparison.json`, `study/study.json` and `study/P111-comparison.tsv`. A blank group list means no group passed that policy. NOT_DISPLAYED identifies rows added for sensitivity checks or reconciliation.
