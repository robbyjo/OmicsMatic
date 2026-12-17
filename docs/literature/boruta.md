# Boruta feature selection

Use `boruta r` to inspect feature importance in a single regression or classification fit. Use `boruta python` to combine decisions across balanced binary classification fits. Use `boruta summarize` to compare an existing table of reported decisions in Java. Replace `omicsmatic.jar` with the JAR path. Write each run to a new directory.

**Keep selection separate from evaluation.** Rows visited during feature selection should be excluded from independent performance estimation. Estimate transformations using the appropriate training data. For nested cross-validation, repeat selection inside each training fold.

## Warnings and failures

| Exit | What to do |
| --- | --- |
| **3 · SKIP3** | Restore missing inputs or select an installed interpreter with the listed libraries. If installation is unavailable, skip the affected fit. No R or Python runtime is needed to summarize a table. |
| **2 · FAIL2** | Check the diagnostic for invalid columns, sample membership, incompatible results, a failed fit or an empty Python selection. Correct the problem and retry in a new directory. |
| **0** | Read `analysis-status.json`, `manifest.yaml` and any `WARNINGS.md`. Inspect the recorded versions, dropped rows, tentative decisions and sampling plan before proceeding. |

The command never installs packages. SKIP3 and FAIL2 leave no partial feature results. Input and worker hashes are recorded in the manifest. The default timeout is 1,800 seconds per worker. Adjust it with `--timeout`.

## Inputs

Start a UTF-8 tab-separated file with `id`, `response` and at least two numeric predictors. Plain TSV and `.tsv.gz` are supported. Supply distinct, nonblank IDs and a varying numeric regression response or classification labels. Use at least four observations and at least two records per class. The worker receives row and feature aliases, with `columns.tsv` mapping the feature aliases to input names. Names supplied via `--features` or `--preserve` belong in a one-column TSV headed `feature`.

## R Boruta

The validated environment used R 4.6.1, Boruta 9.0.0 and ranger 0.18.0. Install in an appropriate R library. The article reports version 9.0. The pinned [CRAN archive](https://cran.r-project.org/src/contrib/Archive/Boruta/Boruta_9.0.0.tar.gz) has SHA-256 `7deeee7ae76a96cb3a51b977379c0d66963a8e7b8a69af5cac73ad5b9965bfe5`.

```r
install.packages("ranger")
install.packages("https://cran.r-project.org/src/contrib/Archive/Boruta/Boruta_9.0.0.tar.gz",
                 repos = NULL, type = "source")
```

```text
java -jar omicsmatic.jar boruta r --input study.tsv --task regression --features variables.tsv --missing omit --out r-selection
```

Choose `--task classification` for categorical outcomes. Set `--rscript` to select R. The optional feature list intersects the input columns in requested order. Missing names produce a warning. Missing data fail by default. Use `--missing omit` explicitly for complete cases across the response and selected columns, treating blank fields, `NA` and `NaN` as missing. Review `omitted.tsv`.

[P168](https://doi.org/10.1038/s41588-026-02697-6) describes a 0.05 significance threshold in the results. Its [released wrapper](https://github.com/comp-med/seer-pqtl-elgh/blob/81413cefd32520d036c53f88e8c2922db55546c0/functions/boruta_feature_selection.R#L11-L43) leaves the Boruta threshold unspecified. This command follows the released call. Boruta 9.0.0 defaults to 0.01 with multiple-testing adjustment, using ranger importance. The worker uses one thread, seed 42 and up to 100 runs. The seed and maximum can be changed with `--seed` and `--max-runs`.

- `features.tsv` retains the original decision, final decision, finite run count, median finite importance and a selection flag. Only final confirmations are selected. The default calls `TentativeRoughFix` when tentative decisions remain. It compares median importance to the median maximum shadow importance. This resolution is heuristic. Use `--rough false` to leave tentative entries unresolved.
- `history.tsv` retains the original importance trajectory and shadow statistics. A trailing `-Inf` indicates an inactive rejected variable. The median omits those entries. The paper's plot and annotation joins are outside this numeric command.

## BorutaPy

Use CPython 3.10.13 with [the pinned dependencies](boruta/requirements.txt) in an isolated environment. For example, on Windows from the repository root, run

```powershell
python -m venv .venv-boruta
.venv-boruta\Scripts\python.exe -m pip install -r docs/literature/boruta/requirements.txt
```

```text
java -jar omicsmatic.jar boruta python --input numeric.tsv --positive yes --memberships matched.tsv --preserve retained.tsv --python .venv-boruta\Scripts\python.exe --out selection
```

Use an environment's `bin/python` on Unix. `versions.tsv` includes a SHA-256 for the Python module. The installed BorutaPy 0.4.3 implementation matched [the study's bundled source](https://github.com/astrazeneca-cgr-publications/milton-release/blob/430fb8695453aca6e96c9de20c9bdc1899f34410/boruta/boruta_py.py) byte for byte.

[P250](https://doi.org/10.1038/s41588-024-01898-1) describes half of the training cases and nine iterations with equal numbers of controls. The [publication configuration](https://github.com/astrazeneca-cgr-publications/milton-release/blob/430fb8695453aca6e96c9de20c9bdc1899f34410/milton/publication_config.py#L34-L44) discusses matched controls and preserved predictors. The small 67-trait panel skips selection. Where matching matters, supply the actual assignments prepared upstream.

- **Supplied membership** uses a two-column TSV headed `iteration` and `id`. Number iterations consecutively from 1. Provide the same set of at least two positives each time, plus an equal count of distinct negatives per iteration. Controls may recur between iterations. The tool checks membership integrity. You must verify age, sex or other matching criteria separately.
- **Random membership** is available when `--memberships` is omitted. It uses one fixed random subset of half the positives, rounded down, with a fresh equal-sized negative sample per iteration. This is unmatched sampling. Use `--cases all` only when the input already identifies the selection cases. The default `--repeats 9` and the case option apply only to random membership. Plans are limited to 100 iterations and ten million membership entries.
- **Estimator settings** follow the [released selection code](https://github.com/astrazeneca-cgr-publications/milton-release/blob/430fb8695453aca6e96c9de20c9bdc1899f34410/milton/analysis.py#L205-L245). Each fit uses a depth-five class-balanced random forest with automatic tree count. One thread and deterministic Java seeds make repeat checks possible. `--max-iter` defaults to 100. The study's actual seeds and processed training rows are unknown.
- **Selection rule** takes the union of rank-one results. `--preserve` explicitly retains named columns, including covariates. At least one additional predictor must qualify. The original code tested for a two-feature result. This interface checks the actual preserved set. Optional `--include-rank-two true` reproduces the release's rank comparison. **Rank two can include rejected features when there are no weak features.** Review `support` and `weak` in `ranks.tsv`.
- **Outputs** include `features.tsv` with rank counts, weak counts and the preserved and selected flags. `memberships.tsv` is reusable with the same input table. `seeds.tsv` gives the two seeds per iteration. `unused.tsv` lists rows absent from all selection sets. It does not certify independence from other processing.

## Summarize reported decisions

```text
java -jar omicsmatic.jar boruta summarize --input decisions.tsv --out checked
```

Use these five columns in order, separated by tabs.

| group | feature | platform | median | decision |
| --- | --- | --- | ---: | --- |
| comparison1 | variability | A | 2.42 | Confirmed |
| comparison1 | mean | A | -0.19 | Rejected |

Each group, feature and platform triple must be unique. The Java implementation gives counts per group in `summary.tsv` and orders entries by decreasing median within each group in `ranked.tsv`. Equal values share the same rank. The next rank includes the tied rows in its count. Decisions are supplied values, including any tentative calls. A median alone cannot establish a Boruta decision.

## Validation and scope

Use the [P168 supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx) under its original filename in a separate directory. Run [the verifier](boruta/verify.py) with Python 3.11 or later and openpyxl. Select the pinned Python and R environments above for the actual fits.

```text
python docs/literature/boruta/verify.py --inputs study-files --jar omicsmatic.jar --rscript Rscript --python .venv-boruta\Scripts\python.exe --out comparisons.json
```

- P168 Supplementary Table 2 provides five public quality measures and a reported correlation response. The comparison uses 2,460 complete rows and records the 2,960 omitted rows. A separate direct R call on the original names checks importance histories and decisions. The five-predictor example does not reconstruct the paper's complete feature set or matching.
- Supplementary Table 12 gives 932 reported decisions across eight comparisons. Java preserves all 313 confirmations and 619 rejections. Counts, scores and within-group order are checked independently. This table addresses replication, a separate outcome from the Table 2 example.
- A weak-signal classification fixture checks tentative decisions with and without the rough fix. The independent R comparison retains inactive values in the history and computes medians over finite entries only.
- The Python comparison refits nine balanced numeric samples and checks all 72 ranks and both support flags. It also replays two supplied assignments with rank-two inclusion enabled. The study's individual records and upstream transformations are outside these checks. No package execution on private study participants is required.
