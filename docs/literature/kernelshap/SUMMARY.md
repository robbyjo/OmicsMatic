# Summarizing Kernel SHAP results

`kernelshap summarize` ranks features or feature groups by their average absolute contribution to a model prediction. Feed it the `shap.tsv` written by either explaining command. Keep the prediction scale and background with the summary. In the P191 analysis notebook, the prediction was the fitted model’s log-odds at `lambda.min`. [Study analysis code](https://github.com/asgarilab/SDoH-GeneticRisk-Biobank-MCA/tree/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb)

```text
omicsmatic kernelshap summarize --values fit/shap.tsv --out individual-features
omicsmatic kernelshap summarize --values fit/shap.tsv --feature-groups feature-groups.tsv --strata strata.tsv --out grouped
```

| File | Required tab-separated columns | Meaning |
| --- | --- | --- |
| SHAP values | `sample`, `output`, `feature`, `shap` | One finite signed contribution per sample, output and feature. Each output may describe a different set of people or a different model. Within one output, every person must have the same set of features. |
| Feature groups (optional) | `feature`, `group` | Select features and assign each selected feature to one group. Without this file, the command reports importance for each individual feature. |
| Strata (optional) | `sample`, `stratum` | Assign each explained sample to a stratum. Without this file, the command summarizes all supplied people within each output. |

For a group containing two features with SHAP values +0.8 and −0.7, that person's absolute group contribution is 0.1. The command averages these absolute group contributions across people. With individual features, it averages the absolute SHAP values of each feature. The result table `importance.tsv` gives the sample count, mean and descending rank. Exact ties receive the same rank.

A stratum file splits an existing set of explanations. To reproduce a group-specific training background, recompute the SHAP values with that background before summarizing. In P191, the whole-cohort and ancestry-specific backgrounds were sampled separately. When combining results from different models, use distinct output labels for different outcomes and scales. [AJHG study](https://doi.org/10.1016/j.ajhg.2026.05.014)

**Check `WARNINGS.md` for omitted features and unused stratum assignments.** Duplicate contributions, incomplete feature sets, nonfinite values and missing stratum labels stop the analysis with exit code 2. Correct the input and retry in a new output directory. Review the explaining command’s convergence diagnostics alongside approximate attributions.
