# Cell composition with pertpy 0.4.0

The [R020 human atlas study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) tested 15 binary exposures across 17 cell identities. Its [executed notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig2_map_to_primary/protocol_composition/08_cell_composition_analysis_scCODA.ipynb) identifies pertpy 0.4.0. It rotates the reference identity, then combines results across all fits. This command uses that release of the scCODA model. The separate `sccoda` command uses scCODA 0.1.9.

**Check diagnostics before interpreting fitted effects.** Inspect `WARNINGS.md`, `analysis-status.json`, `diagnostics.tsv` and `runtime.log`. Divergences mean the sampler may have missed parts of the posterior. Do not interpret affected estimates. Check sample counts, study design and model suitability. Consider increasing warmup and `--target-accept` and rerun in a new directory. Check sensitivity to seed and settings. Increasing the target does not guarantee convergence. A completed fit or a majority vote alone does not establish reliability.

**SKIP3** indicates a missing input, interpreter or runtime prerequisite. Restore the named input or install the pinned environment if permitted. Otherwise skip the analysis. **FAIL2** indicates invalid data, a failed process or an inconsistent result. Correct the reported issue before retrying. No partial effect tables are published on failure.

## Installation for fitting

Use an isolated Python 3.11 environment. The tested Windows runtime used Python 3.11.18. The [dependency list](pertpy/requirements.txt) pins all 52 installed distributions for this scoped environment. The commands below use a POSIX shell. On Windows use the virtual environment’s `Scripts\python.exe` and omit the shell variable assignment.

```sh
python3.11 -m venv pert-env
PY=pert-env/bin/python
"$PY" -m pip install -r docs/literature/pertpy/requirements.txt --no-deps
```

Use the original [PyPI wheel](https://pypi.org/project/pertpy/0.4.0/). The adapter checks both inference modules by SHA-256 and imports them directly, avoiding unrelated pertpy components. NumPyro 0.11.0 is important. In testing, 0.13.2 failed to initialize this model. The adapter uses the CPU and does not modify the installed code.

## Run

Use plain UTF-8 TSVs with a header. Append each command to `java -jar omicsmatic-<version>.jar` and choose fresh output paths.

```text
pertpy fit --counts counts.tsv --covariates exposures.tsv --python pert-env/bin/python --out fits
pertpy consensus --effects fits/effects.tsv --out summary
pertpy votes --votes published.tsv --out decisions
```

**fit** accepts one row per biological sample, with a first column named `sample` in both files. Provide one nonnegative integer count column per cell type. Provide one 0/1 column per covariate in the second file. Sample sets must match. The adapter aligns rows by ID, checks that samples and cell types have positive totals, and requires a full-rank additive design including the intercept. It contrasts 1 with 0. The order of the count columns determines reference order. Internal aliases keep labels independent of formula parsing. For the R020 analysis, prepare counts by biological sample and reviewed regional identity using the exclusions in the paper. Annotation and sample preparation are separate steps.

The model runs one NUTS chain per reference, with 1,000 warmup steps, 10,000 draws and target acceptance 0.8. Override with `--warmup`, `--draws` and `--target-accept` in (0,1). `--timeout` applies to the entire rotation and defaults to 86,400 seconds. The study did not specify fixed random keys. Here `--seed` defaults to 67 and increments by one per reference. Retain the seed, diagnostics, software versions and input hashes with the results. The log records upstream messages. `effects.tsv` includes inclusion probabilities, final parameters and log2 fold changes. `consensus.tsv` contains the Java summary.

**consensus** works in Java on a complete effect table with columns `reference cell_type covariate parameter log2_fold_change`. Preserve all reference rows and zero parameters. Include every combination exactly once. The final parameter is the pertpy value after selection. Each nonzero parameter contributes a vote. The denominator includes the cell type’s own reference run, which cannot vote for itself. A strict majority is required. The reported effect is the mean log2 fold change **over contributing fits**, with zero reported for pairs without a majority. A zero parameter can have nonzero log2 fold change. Such values do not contribute to the mean.

**votes** takes a complete aggregate grid with columns `cell_type covariate votes`. Include every cell type and all zero counts. The number of distinct cell types gives the reference count. The output contains decisions and proportions only. Counts alone cannot recover the original per-reference estimates. Both Java commands accept saved inputs without Python.

## Validation and scope

Use [verify.py](pertpy/verify.py) under Python 3.11 or later with `--jar FILE --java EXE --python PYTHON3_11 --source DIR --work NEW --receipt NEW.json`. Place the [pinned notebook](https://raw.githubusercontent.com/theislab/neural_organoid_atlas/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig2_map_to_primary/protocol_composition/08_cell_composition_analysis_scCODA.ipynb) in DIR as `sccoda.ipynb`. The verifier reads saved outputs without executing notebook code.

* The published 255 vote counts yielded exactly 45 majority calls. Their locations agree with all nonzero entries in the separately displayed fold-change matrix. No study samples were refit and the original effect magnitudes were not reconstructed.
* A synthetic 24-sample comparison covers three reference fits with 30,000 total posterior draws. The numerical check uses the recorded CPU results. Differences in the numerical platform may change the sampler trajectory. **The original synthetic fit had 1,573 divergent draws.** This test checks software behavior and warning propagation. Those estimates are unsuitable for inference.
* Additional checks cover ties, duplicate or missing references, self-votes, invalid values, sample mismatches and missing prerequisites.
