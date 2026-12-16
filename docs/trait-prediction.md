# Trait prediction and gene–environment interactions

The papers describe larger analyses, including cohort selection and trait definitions. The comparisons below test the specified operations. They do not reproduce participant-level study findings.

| Paper and use | Command and guide | Validation |
|---|---|---|
| [R024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/) imputed MRI features from published predictors. | [`brainxcan score`](brainxcan.md) applies weights in Java. A separate `calibrate` operation adjusts existing statistics. | Public elastic-net models on synthetic genotypes, plus published variance-adjusted results. |
| [R037](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) combined polygenic scores from correlated traits. | [`prsmix combine --mode plus`](prsmix.md) learns an elastic net in Java with fixed training folds. | Independent R glmnet comparisons using synthetic training and evaluation data. The licensed package was not run. |
| R037 also used correlated disease scores to model hospital use. | [`plsrglm`](plsrglm.md) calls R for logistic partial least squares and measures incremental fit over covariates. | Separate fits for each component count using plsRglm 1.7.1. |
| [R040](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/) grouped questionnaire items into environmental variables. | [`consensusclusterplus`](consensusclusterplus.md) runs the original R package, audits consensus and summarizes clusters. | Direct 1.50.0 comparisons on public and synthetic panels. |
| R040 tested genotype–environment interactions for continuous and binary traits. | [`gem-gwas scan`](gem-gwas.md) calculates robust score tests in Java. | Compared with GEM 1.1 on synthetic data. See the guide for handling of missing observations. |

## Before interpreting results

- Keep evaluation samples out of score training and model selection. Verify genome build, allele direction, score coverage and sample identifiers. Define hospital-use contrasts and environment sets before fitting.
- Read warnings alongside output tables. An unavailable estimate is distinct from a zero effect. Use a new output directory for each run.
- **Skipped (exit 3)** means a required runtime or package is missing or incompatible. Follow the named guide to set up the dependency where allowed. Otherwise leave the analysis skipped.
- **Failed (exit 2)** means the run cannot be used. Correct the reported input or model issue before retrying. Do not consume partial results.
