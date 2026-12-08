# BayesDel human variant scores

Use `bayesdel annotate` to retrieve scores for specific alleles. **Select the assembly and score model before matching.** The addAF model includes maximum population allele frequency. The noAF model omits that predictor. Research registration is optional. Commercial users should contact the University of Utah licensing office. [Author distributions](https://bjfenglab.org/BayesDel.html) · [Usage terms](https://bjfenglab.org/)

| Command | Result |
| --- | --- |
| `annotate` | Match a variant TSV or VCF to the author's score table, dbNSFP or GRCh37 UCSC tracks. Returns a status for each requested allele and model. |
| `original` | Run Ensembl VEP and its original BayesDel plugin. Retains the allele and each transcript consequence in TSV and VCF. |
| `benchmark` | Compare continuous scores with binary labels. Exports precision–recall coordinates, average precision, ROC AUC and optionally capped average precision. |
| `severity-odds` | Calculate odds ratios from 2 × 2 counts and pairwise model contrasts as in P103. |
| `evidence` | Apply the published missense noAF evidence bins or audit P174's addAF figure colors. |

See the [native annotation guide](ANNOTATION.md), [VEP guide](ORIGINAL-VEP.md) and [original score comparisons](ORIGINAL.md). The [paper audit](PAPERS.md) documents the denominators and limits of the reconstructions.

```sh
omicsmatic bayesdel benchmark --input observations.tsv --label case --score noAF --unit subject --max-positives 2982 --out score-ranks
omicsmatic bayesdel severity-odds --input counts.tsv --out severity
omicsmatic bayesdel evidence --input missense.tsv --id variant --score noAF --model noAF --out score-evidence
```

For `benchmark`, supply labels 1 and 0. With `--unit`, each person contributes their maximum finite score. Use `--direction lower` for a lower-is-worse predictor, which selects the minimum. Set `--group` for independent strata. Within each stratum use distinct identifiers across cohorts and one label per person. The summary reports units with no usable score. Tied predictions share a threshold. Average precision weights each threshold precision by its increase in recall. ROC AUC gives a tie half credit.

The optional cap integrates the first N recalled positives, clipping the final tie block at N and retaining its threshold precision. Its denominator is N. The P103 all-cases comparison used N = 2,982 and reproduced 0.937072801. Conventional average precision uses every scored positive. The sensitivity analysis restores reference scores for originally missing observations. Leave those missing when reproducing the primary study. [Ranking audit](STUDY-P103-RANK.json) · [Missing-score sensitivity](STUDY-SENSITIVITY.json)

`severity-odds` expects a TSV with columns `phenotype`, `model`, `a`, `b`, `c`, and `d`. The odds ratio is ad/(bc), with log standard error √(1/a + 1/b + 1/c + 1/d). For each phenotype, the pairwise signed contrasts use the authors' independent-variance convention. The output gives both their two-sided formula 2(1 − Φ(|z|)) and a stable upper-tail calculation. The former rounded to zero in 50 published pairwise comparisons. An empty contingency cell leaves the log-Wald statistics blank and produces a warning. [Published count comparison](STUDY-P103-ODDS.json)

`evidence` applies the Pejaver et al. noAF cutoffs for computational evidence in missense variants. Scores at or below −0.36 yield BP4 moderate. Scores above −0.36 through −0.18 yield BP4 supporting. Scores at or above 0.13, 0.27 and 0.50 enter PP3 supporting, moderate and strong, respectively. The intervening interval is indeterminate. For a historical P174 audit use `--model addAF --scheme p174-display`, which outputs direction-only labels and a model-mismatch warning. This reproduces all 11 printed colors. Applying the calibrated noAF score gives agreement for seven. [Original calibration](https://pubmed.ncbi.nlm.nih.gov/36413997/) · [P174 comparison](STUDY-P174.json)

**Warnings and recovery.** Read `WARNINGS.md`, the run status and per-allele statuses. An absent record has no score. Correct a build or reference mismatch before interpreting results. Exit 3 identifies a missing input, index or runtime. Restore that prerequisite and rerun in a new directory. Exit 2 identifies an invalid request or failed analysis. [Build](BUILD.json) · [Packaged study comparisons](BENCHMARK-COMPARISON.json)
