# SelectSim for human co-mutation cohorts

The [R017 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447111/) compared co-occurrence and mutual exclusivity across human primary and metastatic tumors. Use the original R simulation engine for fitting and Java for replication and matched-run analysis. [Validation and limits](literature/selectsim/README.md)

**SKIP3** means a file, R executable or selected SelectSim release is unavailable. Install the indicated version in a separate R library where permitted, supply its Rscript path and retry. **FAIL2** means an invalid input, inconsistent output, provider failure or timeout. Read the reported problem, fix it and choose a new output directory. Inspect `analysis-status.json`, `manifest.yaml`, `WARNINGS.md` and the successful fit’s `engine.log`. Keep all outputs in approved storage. Membership files contain sample IDs.

## Prepare the inputs

Start from [oncokb genie-matrix](literature/oncokb/README.md) output or a directory with the same files. Supply authorized data. A frozen OncoKB lookup is needed only for upstream preparation. Do not use an unassayed gene as a measured negative.

| File | Tab-separated fields |
|---|---|
| `panels.tsv` | Unique `panel` and `directory` per row. Use simple subdirectory names consisting of letters, digits, underscores and hyphens. Reserve `all` for the pooled result. |
| Per-directory `missense.tsv` and `truncating.tsv` | First column `sample`, then one 0/1 column per assayed gene. Both matrices must have identical ordered IDs. |
| `tmb.tsv` | `sample`, `missense_rows`, `truncating_rows` from the original sequenced panel. These counts are separate from gene indicators. |
| Separate `--samples` roster | `sample`, `subtype`, `tumor` and, for matching, `arm` (P or M). Use one row per selected sample, one panel per sample and one tumor class per subtype. |

Use plain TSVs with unique identifiers. The roster defines the analysis population. The program joins burdens and covariates by exact sample ID, transposes each matrix to gene by sample, and passes separate event matrices and burdens to SelectSim. Within each subtype both mutation categories need a positive total burden.

## Fit gene pairs

```sh
java -jar omicsmatic-0.4.1.jar selectsim fit --matrix-dir panels --samples primary.tsv \
  --cohort "MSK Primary" --panels both --scope both --rscript /path/to/Rscript --out msk
```

* Run separately for each cohort. `--panels combined` uses all selected samples and the gene intersection across their panels. `separate` fits each assay independently. `both` adds the combined fit. For a common panel across all four sequencing cohorts, supply the same one-column `--genes` TSV with header `gene` to every combined fit. The program requires each requested gene in every selected panel.
* `--scope pan` pools eligible subtypes. `tumor` fits tumors separately. `both` does both. For each fit use a harmonized tumor label and an appropriate subtype covariate. For a selected set of assays, limit the roster to those assays.
* The default `--minimum 31` follows the article’s more-than-30 criterion. Some [MSK notebook](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/analysis/catalogue/notebook/msk_runs.ipynb) filters include 30. Use `--minimum 30` when following those calls. SelectSim uses a strict greater-than comparison on the count of altered samples. The threshold passed is 0.001 times the sample count, rounded to the nearest integer for panel cohorts and unrounded for `TCGA`.
* Default settings use [SelectSim 0.0.1.3](https://github.com/CSOgroup/SelectSim/tree/2e4dd3b15ca265c2b17ea8a0ddb5e99fdc5dc0ca), 1,000 simulations, seed 42, one worker, lambda 0.3, fold-change parameter 1, and maximum FDR 0.25. Use `--provider-version 0.1.6` explicitly for the [current API](https://csogroup.github.io/SelectSim/reference/selectX.html). The older package uses `tao` and the newer one uses `tau`. The adapter verifies the installed version before fitting. Use `--permutations`, `--seed`, `--cores` or `--timeout` (seconds) as needed. Check memory for large simulations. Reference comparisons use a single worker.

`runs.tsv` records eligible genes, panel size and requested and retained simulations. `membership.tsv` records the exact analysis membership. `pairs.tsv` retains every pair produced by the provider, including support, overlapping events, weighted effect size (`wES`), stratified FDR (`nFDR2`) and direction (`CO` or `ME`). A significant result alone does not establish causation.

## Replication across primary cohorts

```sh
java -jar omicsmatic-0.4.1.jar selectsim replicate --input combined.tsv --out agreement
```

Stack the **unfiltered** results, with one header. Required columns are `Cohort`, `Panel`, `Tumor_run`, `SFE_1`, `SFE_2`, `type`, `nFDR2`. Use the exact cohort labels `TCGA`, `MSK Primary` and `DFCI Primary`. Use `Pan-can` for pooled rows and a harmonized tumor class otherwise. An optional `Mapped_Tumor_run` column overrides individual tumor labels. Keep distinct assay or subanalysis names within a harmonized class. Reserve `all` for the combined analysis.

In `replication.tsv`, `consistent` requires the same direction in at least two primary cohorts, with nFDR2 strictly below 0.25. An all-panel test overrides panel-specific rows whether significant or not. Absent all-panel rows are interpreted as untestable. A tumor class must be represented in all three cohorts. The inclusive columns show the sensitivity to allowing equality and checking the all-panel veto within direction as in the [pan-cancer notebook](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/analysis/catalogue/notebook/catalouge_consistent.ipynb). Review every `different_support` row. Several panels from one cohort count only once.

## Matched primary and metastatic samples

```sh
java -jar omicsmatic-0.4.1.jar selectsim fit --matrix-dir panels --samples matched.tsv \
  --cohort MSK --scope matched --rscript /path/to/Rscript --out resampled
java -jar omicsmatic-0.4.1.jar selectsim compare --input resampled/pairs.tsv --out comparison
```

For the paper’s MSK comparison restrict the roster to the 505 and 468 assays. Confirm their common gene list against the analysis edition. Use `subtype` as the matching stratum. R selects 80% of the smaller eligible arm in each shared stratum, rounded to the nearest integer. It generates ten primary and ten metastatic rosters without replacement within a run. Another twenty rosters combine primary and metastatic samples within each stratum, rounding the metastatic half to even at ties. All rosters are drawn before fitting. Each fit uses the configured seed. The outputs retain arm and run. See the [sampling notebook](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/analysis/primary_met/notebook/data_processing.ipynb).

Read [matched output definitions](literature/selectsim/matched.md) before interpreting categories. The main rule uses fewer than two significant runs in the opposite group. The separate notebook sensitivity allows two and uses a different null distribution. Both summaries require all ten runs per arm. Missing measurements remain distinguishable from zero effects.
