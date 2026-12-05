# scCODA cell-type composition analysis

Use scCODA to test whether the *relative abundance* of cell types changes with a sample-level condition. Each row in the model represents one biological sample. The original scCODA 0.1.9 CPU runtime fits the Bayesian model. Java can build the count table from cell annotations and recompute credible effects from a saved posterior summary. [Original software](https://pypi.org/project/scCODA/0.1.9/) · [Method](https://doi.org/10.1038/s41467-021-27150-6)

## Prepare and fit a model

Start with a UTF-8 tab-separated cell annotation file, optionally gzip-compressed. Each row represents one cell. Select the column identifying the biological sample and the column holding the cell type. Repeat `--covariate` to include additional sample-level fields, each with one value per sample.

```sh
java -jar omicsmatic.jar sccoda aggregate \
  --cells cell-annotations.tsv.gz --sample-column donor --cell-type-column annotation \
  --covariate Condition --out composition

java -jar omicsmatic.jar sccoda fit \
  --counts composition/results/counts.tsv --covariates composition/results/covariates.tsv \
  --formula Condition --baseline Condition=Ctrl --out condition-fit

java -jar omicsmatic.jar sccoda effects \
  --statistics condition-fit/results/effect-statistics.tsv --fdr 0.01 --out effects-fdr01
```

For an existing count matrix, start with `fit`. Its two plain TSV inputs have the following layout.

| File | First column | Remaining columns |
| --- | --- | --- |
| `counts.tsv` | `sample_id`, unique per row | One column per cell type with nonnegative whole counts and a positive total per sample |
| `covariates.tsv` | `sample_id`, the same complete set of IDs | Model covariates, such as condition, age or collection site |

The fitter matches design rows by sample ID. Java aggregation sorts ordinary string sample and cell-type labels by Unicode code point, fills absent sample–type combinations with zero, and reports how many rows lacked either label. Repeated rows count as repeated cells. Resolve duplicate cell observations before aggregation when necessary.

## Choose the comparison

`--formula` accepts right-hand-side model terms with an intercept. Use named columns and Patsy operators such as `Condition + age`, `Condition * site` and `Condition:site`. Numeric-looking columns are continuous by default. `--baseline Condition=Ctrl` explicitly treats that field as categorical and selects its comparison level. The option can be repeated for separate fields.

`--reference` selects the **cell type** used as the abundance reference. Supply a cell-type name, a zero-based column index or `automatic`. An exact column name takes precedence over a numeric index. Under the release default, automatic selection considers types absent in strictly less than 5% of samples and chooses a type with the lowest variance-to-mean ratio of its relative abundance. `--reference-absence` changes this eligibility cutoff. Record the reference cell type and the covariate baseline when comparing fits.

## Sampling and output

The default fit uses the release's `sample_hmc` settings of 20,000 results, 5,000 burn-in iterations, ten leapfrog steps and step size 0.01. The release passes burn-in to TensorFlow Probability and also slices its returned trace. These settings retain 15,000 draws. With only one to three retained draws the original still returns an object, but posterior uncertainty cannot be estimated reliably. The workflow preserves it with a warning. OmicsMatic sets the Python, NumPy and TensorFlow seeds to 1 by default. The original sampler calls TensorFlow Probability without an explicit chain seed. Repeated CPU runs at the same settings and seed have produced different posterior draws. Save the NetCDF posterior when results must be reproduced exactly. Use `--seed`, `--draws`, `--burnin`, `--adapt-steps`, `--leapfrog` and `--step-size` to specify a different run.

| Fit output under `results/` | Contents |
| --- | --- |
| `intercepts.tsv` and `effects.tsv` | The original fitted summary tables, including model parameters and expected sample counts |
| `effect-statistics.tsv` | Sufficient statistics for native credible-effect decisions at another expected FDR |
| `posterior.nc` | Grouped posterior draws and sampler diagnostics for independent inspection |
| `run.json` | Actual package versions, model/reference settings, draw count, acceptance, divergences, warnings and output hashes |

`sccoda effects` writes the re-evaluated effect table and decision threshold. Changing FDR uses the same fitted posterior and requires no further HMC sampling. A change in cell-type reference, sample design or count matrix requires a new fit. [Native effect calculations](EFFECTS.md)

**UNREPORTABLE FIT means the saved draws cannot support inference.** A run with zero accepted proposals or a divergence flag on every retained draw keeps its original tables and posterior for diagnosis. Inspect the trace, choose suitable sampling settings, and check independent chains before using effect calls. Recomputing FDR on those same draws cannot repair the fit.

**Every original fit uses one chain.** Between-chain convergence cannot be estimated from that fit. Inspect the posterior, acceptance rate and divergences, and compare independent seeds when interpreting sensitive effects. The release also replaces zero cell counts with 0.5 after selecting its reference. OmicsMatic reports this when it occurs. A result directory with warnings includes the original scientific outputs whenever the fit completed.

## Install or recover the runtime

On Linux, install the pinned CPU environment with an existing Python 3.10 interpreter. Use a new absolute prefix. The directory below is the default location used by the Java command.

```sh
bash tools/literature/sccoda/install_cpu.sh \
  "$HOME/.local/opt/omicsmatic/sccoda/0.1.9" /path/to/python3.10
```

Use `--python /path/to/venv/bin/python` or `SCCODA_PYTHON` for another location. The native `aggregate` and `effects` commands need only the OmicsMatic JAR. Each command writes to a new output directory.

**SKIP3 means an input or required runtime was unavailable.** Read `WARNINGS.md`, restore the named input or install the pinned runtime where allowed, then retry using a new output directory. **FAIL2 means input validation, model execution or output verification failed.** Inspect the stated error and `original.log` for HMC runs. Resolve the sample IDs, model settings or runtime error before retrying. An existing result directory is preserved.
