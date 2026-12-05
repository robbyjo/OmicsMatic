# SEAK rare-variant association tests

SEAK tests a set of precomputed gene scores or genotype columns against a phenotype. `seak test` runs the original SEAK 0.4.3 software. `seak test-native` computes the independent-sample quantitative and binary score tests in Java. The original route also fits the quantitative mixed model with a supplied kinship matrix. [SEAK source](https://github.com/HealthML/seak/blob/2d49c3977b22ed26587c864967726ab3bb6ba70e/src/seak/scoretest.py) · [DeepRVAT study](https://doi.org/10.1038/s41588-024-01919-z)

## Test gene impairment scores

```sh
java -jar omicsmatic.jar seak test-native \
  --samples phenotypes.tsv --phenotype LDL --covariates age,sex \
  --deeprvat impairment --out ldl-association
```

Use the run directory from either `deeprvat score` or `deeprvat score-native`. OmicsMatic checks the original result hashes and uses the mean gene score. Each gene is a separate one-column test unless a set map is supplied. The ensemble grouping used for the scores is recorded in the SEAK manifest. Select the grouping when generating the scores. [DeepRVAT scoring options](../deeprvat/WORKFLOW.md)

For other data, use `--scores scores.tsv` instead. Supply a sample-by-feature matrix with `sample_id` in the first column and a unique feature ID in each remaining header. The phenotype table also starts with `sample_id`. IDs can appear in different orders and must identify the same samples. Select one quantitative column with `--phenotype` or specify `--trait binary` for a phenotype coded as 0 and 1. Named covariates are numeric. Encode categorical covariates before running. An explicit missing phenotype (`NA` or `NaN`) excludes that individual and is counted in the report. Check that count before interpreting tests. The Java command loads a supplied score TSV into memory. For a large original DeepRVAT run, pass its result directory so Java can read the NPY score matrix in column blocks.

## Test variant sets and condition on common signals

```sh
java -jar omicsmatic.jar seak test \
  --samples phenotypes.tsv --phenotype asthma --trait binary --covariates age,sex \
  --scores genotypes.tsv --sets genes.tsv --kernel linear \
  --condition common-dosages.tsv --condition-sets local-signals.tsv \
  --out conditional-asthma
```

| Input | Columns and interpretation |
| --- | --- |
| `--sets` | `set_id`, `feature_id` and optional `weight`. List each feature once per set. An omitted weight is one. |
| `--condition` | `sample_id` followed by columns of measured conditioning dosages, aligned by ID. |
| `--condition-sets` | `set_id` and `feature_id`, selecting conditioning columns separately for each set. With no map, all supplied conditioning columns apply to every set. A set omitted from a supplied map is tested unconditionally and is identified in the output. |
| `--kinship` | For the original quantitative mixed model, supply a symmetric sample-by-sample matrix with row IDs in `sample_id` and sample IDs in the column headers. |

The linear kernel retains the weighted columns and tests their joint contribution. The burden kernel sums the weighted columns and tests that single burden. Scaling a genotype column by a weight gives it a squared weight in the linear kernel. Provide a prepared design when the biological annotation or kernel construction requires an upstream transformation.

The DeepRVAT study included independent common variants within 500 kb as **fixed covariates**. This is the default `--condition-mode covariate`. Supply the study-specific variant map and measured dosages to repeat it. The distinct `--condition-mode g2` uses the quantitative SEAK conditional score formula. Replacing one mode with the other can change the null variance and the result. [Published conditional analysis](https://doi.org/10.1038/s41588-024-01919-z)

## Install the original runtime on Linux

A compatible Python 3.8 interpreter with venv support and a working C/C++ compiler are required. From the project checkout, run the installer with a new user-owned prefix and a writable download directory.

```sh
bash tools/literature/seak/install_cpu.sh \
  "$HOME/.local/opt/omicsmatic/seak/0.4.3" /path/to/python3.8 /path/to/downloads
```

The installer verifies the pinned SEAK source archive and exercises the compiled Davies routine before making the launcher available. For a different prefix, pass its `bin/python` with `--python`. If installation is unavailable, the Java command covers independent-sample models. A quantitative kinship analysis requires the original runtime.

## Interpret the results

Read `results/tests.tsv` together with `results/run.json`. Each row gives the set ID, sample and feature counts, number of conditioning variables, kernel, score statistic, p-value, tail calculation, and status. The quantitative independent-sample model also reports a coefficient and **coefficient variance** when a single score column is tested without G2 conditioning. A burden produces one tested column. A multi-column linear kernel has no single signed effect.

The default `--method auto` follows the DeepRVAT association callback. It begins with SEAK’s Davies calculation and retries a negative returned p-value using the saddlepoint approximation. SEAK can itself fall back to saddlepoint when the Davies calculation fails or gives zero. Single-eigenvalue and zero-statistic cases have their own source behavior. Use the per-row `method` and `message` fields to identify what actually ran. [DeepRVAT association code](https://github.com/PMBio/deeprvat/blob/f0a2e2535e32128b67c97b48b48082e6f344a173/deeprvat/deeprvat/associate.py)

**UNREPORTABLE** rows retain the diagnostic from the attempted calculation. Check phenotype variation, separation for binary outcomes, rank of the covariates, conditioning variables and score variation. A run where every test is unreportable retains its diagnostic table and exits with code 2. A mixed run keeps the usable tests, flags the others and writes `WARNINGS.md`. P-values are nominal. Define the intended multiple-testing family separately for study-wide inference.

**SKIP3** means an input, runtime or required model implementation was unavailable. Restore the specified input or install the original environment where permitted. Use `--python /path/to/bin/python` or `SEAK_PYTHON` to select it. The scorer also recognizes the verified DeepRVAT CPU environment. **FAIL2** identifies malformed inputs, an execution error or a wholly unreportable analysis. Inspect `WARNINGS.md`, `original.log` when present, and the per-set messages, then retry with a new output directory.

## Qualification

On the two genotype fixtures distributed with SEAK, the Java command matched 90 quantitative and binary set-test results. The largest absolute p-value difference was 7.89 × 10⁻¹⁴. The upstream adapter matched 144 results, including quantitative kinship models, to within 2.23 × 10⁻¹⁶ in p-value. In the DeepRVAT authors’ simulated example, both commands accepted the original and Java gene-score formats and reproduced results from the corresponding score tables. [Native comparisons](NATIVE-COMPARISON.json) · [Original-runtime comparisons](ORIGINAL-PACKAGED.json) · [DeepRVAT interoperability](DEEPRVAT-INTEROP.json)

The study report identifies the DeepRVAT paper’s published associations and the separate tests run on public human genotype and phenotype data. It documents cohort sizes, covariate choices and fits that could not support inference. [Study comparisons](STUDIES.md)
