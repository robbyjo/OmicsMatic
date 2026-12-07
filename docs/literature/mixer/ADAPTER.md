# Original MiXeR fits and tests

P035 used MiXeR 1.3 to estimate psychiatric-disorder polygenicity and the number of shared causal variants. Its bivariate analysis included eight disorders selected after a univariate power and fit assessment. The `mixer` command runs the univariate and bivariate engines shipped with CoMorMent MiXeR 1.3.0. The embedded source commit is `ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b`; its log identifies the engine as 1.2.0. [P035 methods](https://doi.org/10.1038/s41586-025-09820-3) · [Tagged distribution](https://github.com/comorment/mixer/tree/v1.3.0) · [Embedded engine](https://github.com/precimed/mixer/tree/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b)

## Inputs and workflow

Supply original MiXeR-format GWAS summary statistics with the fields `SNP A1 A2 N Z`, PLINK BIM reference files, and corresponding binary LD files produced by the original MiXeR engine. Check that the allele labels correspond to the sign of Z, the reference build is appropriate for the GWAS, and the LD panel matches the ancestry of the samples. An `@` in the BIM or LD filename expands to each numeric chromosome in `--chr2use` (default `1-22`). A chromosome subset changes the reference universe and derived causal counts.

```sh
# Use the same per-replicate variant selection for the two individual fits and their joint fit.
mixer_jar=/path/to/omicsmatic-0.4.1.jar
panel=/path/to/reference/1000G_EUR_Phase3_plink
bim="$panel/1000G.EUR.QC.@.bim"
ld="$panel/1000G.EUR.QC.@.run4.ld"
extract="$panel/1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep1.snps"

java -jar "$mixer_jar" mixer fit1 --trait1-file first.sumstats.gz \
  --bim-file "$bim" --ld-file "$ld" --extract "$extract" --threads 1 --out first.fit.rep1

java -jar "$mixer_jar" mixer fit1 --trait1-file second.sumstats.gz \
  --bim-file "$bim" --ld-file "$ld" --extract "$extract" --threads 1 --out second.fit.rep1

java -jar "$mixer_jar" mixer fit2 --trait1-file first.sumstats.gz --trait2-file second.sumstats.gz \
  --trait1-params first.fit.rep1/original/model.json --trait2-params second.fit.rep1/original/model.json \
  --bim-file "$bim" --ld-file "$ld" --extract "$extract" --threads 1 --out pair.fit.rep1

java -jar "$mixer_jar" mixer test1 --trait1-file first.sumstats.gz \
  --load-params first.fit.rep1/original/model.json --bim-file "$bim" --ld-file "$ld" --threads 1 --out first.test.rep1

java -jar "$mixer_jar" mixer test2 --trait1-file first.sumstats.gz --trait2-file second.sumstats.gz \
  --load-params pair.fit.rep1/original/model.json --bim-file "$bim" --ld-file "$ld" --threads 1 --out pair.test.rep1
```

Run `test1` for the second trait with its own fitted parameters. The authors' real-data example used twenty separate SNP selections for the fitting stage. Each test reused the matching replicate’s fitted model and evaluated it on the unpruned reference. Keep each trait pair, variant selection, reference, seed and output directory identifiable. A failed replicate can be repeated with the same inputs and a fresh output directory. For a mixture summary across replicates, use `mixer combine` on the corresponding JSON paths. Native `architecture`, `eligibility`, and `overlap` support post-fit model summaries and the paper's reporting. [Original SCZ–intelligence example](https://github.com/comorment/mixer/blob/v1.3.0/usecases/mixer_real/MIXER_REAL.job) · [Native methods](NATIVE.md)

| Options | Meaning |
|---|---|
| `--runtime-dir`, `--python`, `--mixer-py`, `--lib` | The default root is `~/.local/opt/omicsmatic/mixer/1.3.0`, containing `bin/python`, `precimed/mixer.py`, and `lib/libbgmg.so`. Point the individual flags at an equivalent installation. Source fingerprints are checked. A rebuilt shared library is identified by its own hash and a warning. |
| `--chr2use`, `--extract`, `--exclude` | Numeric chromosomes, comma-separated numbers or ranges such as `1-4,12,16-20`, and optional original variant-ID lists to include or exclude. All resolved model, trait and reference files are hashed. |
| `--trait1-params`, `--trait2-params`, `--load-params` | Accept the authors' option abbreviations and the canonical spellings ending in `-file`. Preserve trait order during the bivariate fit and test. |
| `--seed`, `--threads`, `--kmax` | Set the original model RNG seed, thread count and numerical sampling count. Omitting an option leaves the original command defaults in effect. A fixed seed and one thread are convenient for comparing calculations. |
| `--fit-sequence`, `--diffevo-fast-repeats` | Optional original optimizer settings. Supply a comma-separated sequence. The default univariate fit uses differential evolution followed by Nelder–Mead. The bivariate fit adds one-dimensional brute-force and Brent optimization. The default test loads the matching fit and adjusts inflation. Record any abbreviated optimization as such. |
| `--randprune-n`, `--randprune-r2`, `--r2min`, `--z1max`, `--z2max` | Control original pruning, the LD threshold and censoring of extreme Z scores. The second-trait threshold applies to bivariate analysis. |
| `--cubature-rel-error`, `--cubature-max-evals`, `--downsample-factor` | Control numerical integration and diagnostic-curve downsampling. |
| `--ci-alpha`, `--ci-samples`, `--ci-power-samples` | Optional original univariate uncertainty estimates. |
| `--power-curve true`, `--qq-plots true` | Add available plots' underlying numbers to a fit. Original tests already compute their associated diagnostics, including univariate power/Q–Q or bivariate joint density/conditional Q–Q. |
| `--timeout-seconds` | Wall-clock limit for the external process. Defaults to 86,400 seconds. |

## Reading results

`original/model.json` preserves the complete original fit or test, including parameters, uncertainty entries, optimizers, reference counts and generated diagnostic curves. `results.tsv` exports the named entries in the original `ci` object as metric, summary and value. `runtime.log` records standard output/error, and `original/model.log` contains the engine log. The manifest records file hashes, original arguments and diagnostic numeric counts. Inspect the optimizer termination codes, information criteria and trait-specific power when interpreting a fit.

In independent four-thread launches on the filtered ADHD–anorexia nervosa chromosome 21 data, 14 of 37 bivariate estimates matched exactly. Of the 23 that differed numerically, seven exceeded the comparison tolerance. The largest absolute difference was 6.68 × 10⁻⁷. Both overlap-boundary AIC decisions agreed. The matching one-thread control gave exactly the same 37 derived values, nine raw model parameters and 137 optimizer numbers in the direct and packaged runs. Use `--threads 1` and the same seed, release, inputs and optimization settings when exact numerical replay is important. [Thread comparison and warnings](STUDY-ADAPTER.json)

| Exit | Outcome and action |
|---|---|
| 0 | Results are available. Read `WARNINGS.md` when present. Examine any unsuccessful optimizer stages, non-finite estimates, empty curves, or numerical warnings before reporting the model. |
| 3 · skipped | Restore the named input or reference, or select the original 1.3.0 Python code, compatible Python dependencies and engine library. Choose a new output directory and rerun. |
| 2 · failed | Correct the input schema, model dimension, variant selection, command options or runtime error. A partial original model or engine log, when available, lives under `diagnostic-original/`. Read the warnings and runtime log before starting a fresh attempt. |
