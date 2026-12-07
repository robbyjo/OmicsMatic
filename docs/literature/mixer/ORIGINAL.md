# Original MiXeR 1.3.0 qualification

P035 used MiXeR 1.3 for univariate polygenicity and bivariate genetic overlap. The authors' September 30, 2022 release identifies container 1.3.0 and publishes its MD5. Its embedded `precimed/mixer` checkout is `ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b`. Inside that verified image, the original Python CLI prints **1.2.0**. Record the wrapper release, image hash and embedded revision together when identifying this software. GSA-MiXeR uses a separate analysis workflow. [P035](https://doi.org/10.1038/s41586-025-09820-3) · [Release and checksum](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/CHANGELOG.md) · [Embedded software](https://github.com/precimed/mixer/tree/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b)

**Twelve paired original and packaged operations passed.** Two independent pruning replicates each included two univariate fits, two univariate tests, one bivariate fit and one bivariate test. Across the model outputs and comparable run options, all 2,170,034 finite numeric values matched exactly, including the signs of zeros. The project reproduced all 5,792 source NaNs and 40 positive infinities. All 196 labelled estimates in the user-facing TSV tables matched their original Python/C++ result fields. The comparison covered the optimizer histories, two 1,002,001-cell densities, conditional and stratified QQ curves, and univariate power curves. The tested JAR SHA-256 was `860656759ca95a5d19eeed8a03321052686b182586cccb3c7606828013dd39f6`. [Complete comparison](ORIGINAL-COMPARISON.json) · [Native architecture and combination checks](NATIVE-COMPARISON.json)

## Runtime and inputs

Both the release-wrapper and embedded MiXeR source declare GPL-3. The historical image has 1,852,837,888 bytes, MD5 `7e233fdc91e9de1f89cb579af3809752` and SHA-256 `93b225aac7bc17de0b59f27dbb5e5203fcf933e507b63ef9d336c9d022f53ade`. The private Linux installation uses the original image's Python 3.8.10, NumPy 1.20.3, SciPy 1.6.2, pandas 1.3.0, numdifftools 0.9.39 and compiled `libbgmg.so`. All eight original Python entrypoint/module files match the embedded checkout's public source byte for byte. [Image and executable digests](ORIGINAL-RUNTIME.json) · [Generation-pinned software and release figure](ORIGINAL-SOURCE.json)

For the authors' partially overlapping trait example, the released SIMU binary generated phenotypes on the project's public HapGen chromosome 21 genotypes, using seed 123 and the authors' three effect components. The archived PLINK2 (January 24, 2020) univariate linear regressions produced 149,454 finite Z scores per trait for 10,000 simulated individuals. Both source causal tables contain 100 nonzero effects. Exactly 50 SNPs are unique to each trait and 50 are shared. The phenotypes have sample correlation −0.0981. A fresh simulation and GWAS using the installed private runtime reproduced all seven phenotype, causal, regression and summary files byte for byte. [Reconstruction](ORIGINAL-RECONSTRUCTION.json) · [Source tutorial](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/usecases/mixer_simu.md) · [Input and truth audit](ORIGINAL-INPUTS.json)

Each GWAS supplied 127,998 SNP IDs in the release's 138,712-SNP EUR chromosome 21 LD panel. The two published pruning lists include 9,403 and 9,529 reference SNPs on chromosome 21, with 1,979 in common. Fitting uses the appropriate pruned list. Testing uses the chromosome-wide panel and reloads that replicate's fitted model. For both traits the original GLM conversion maps `ID, REF, ALT, OBS_CT, T_STAT` to `SNP, A1, A2, N, Z`. PLINK2 tested ALT on all 149,454 rows, while the tutorial labels REF as A1 and retains the T statistic. This reverses both traits' stated effect-allele orientation together. The benchmark preserves the original tutorial convention. Use effect-allele-oriented Z scores when preparing new study data. [Author's job script](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/usecases/mixer_simu/MIXER_SIMU.job) · [Checksums and sample counts](ORIGINAL-INPUTS.json)

## Recovered models

All four univariate fits converged. Across the two pruning panels, the fitted causal counts were 111.62 and 108.57 for trait 1 and 111.68 and 114.65 for trait 2. Each simulated trait had 100 causal variants. Fitting admitted 8,203 and 8,226 tag SNPs, respectively, while unpruned testing admitted 113,396. The four original bivariate optimizer stages also reported convergence for each replicate. [Model and numerical checks](ORIGINAL-COMPARISON.json)

| Fitted bivariate quantity | Prune replicate 1 | Prune replicate 2 | Mean |
|---|---:|---:|---:|
| Trait 1 unique causal variants | 49.66 | 50.68 | 50.17 |
| Trait 2 unique causal variants | 49.72 | 56.76 | 53.24 |
| Shared causal variants | 61.96 | 57.89 | 59.92 |
| Genetic correlation | −0.210 | −0.162 | −0.186 |
| Dice coefficient | 0.555 | 0.519 | 0.537 |

Each unpruned bivariate test standardized its weight vector and selected every 50th tag for the density model. Of 72,754 positive-weight tags, 1,453 remained after this downsampling. The original kernel evaluated 501,501 distinct grid points with 100 Monte Carlo draws per retained tag, totalling 72,868,095,300 bivariate Gaussian-density calls. It reflected those values onto the full 1,001 × 1,001 grid for conditional QQ curves. The two standalone density kernels took 21.35 and 21.13 minutes each on one core. [Density denominator and kernel](ORIGINAL-DENSITY.json)

The fitted 90%-heritability counts averaged 16.00 trait 1 unique, 16.98 trait 2 unique and 19.12 shared. All three round to 0.02 thousand at the precision printed in the original 20-replicate figure. The two-replicate genetic correlation rounds to −0.19, compared with −0.17 in that figure. [Original figure](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/usecases/mixer_simu/mixer_simu_partial.png) · [Numerical comparison](ORIGINAL-COMPARISON.json)

## Original diagnostic warnings

**The univariate empirical QQ curves contain undefined or infinite tail values.** For trait 1, each replicate had 32 NaNs and eight positive infinities. For trait 2, each had ten NaNs and twelve positive infinities. They are in the original overall or MAF/LD-stratified empirical QQ arrays. Review the relevant strata and the project’s `WARNINGS.md` before interpreting the extreme tails. The fitted univariate model parameters were finite. [Original scientific comparison](ORIGINAL-COMPARISON.json)

**The eight bivariate conditional QQ curves also have undefined tails.** In each replicate, 1,534 of 8,000 empirical log-probability values and 1,320 of 8,000 model values were NaN. All 1,002,001 density estimates and fitted architecture estimates were finite. Keep undefined curve entries missing when plotting or comparing tails. [Original diagnostic comparison](ORIGINAL-COMPARISON.json)

## Published examples and scientific scope

The published 20-replicate partial-overlap figure reports approximately 0.02 thousand SNPs per Venn compartment and genetic correlation −0.17. Its Venn counts estimate the subset explaining 90% of SNP heritability, using the original method's 0.319 factor. These are rounded model estimates. The causal design itself contains 50 SNPs in each compartment. A two-pruning-replicate replay uses the same public data, simulation and likelihood implementation and can differ from the 20-replicate mean. [Original published partial-overlap figure](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/usecases/mixer_simu/mixer_simu_partial.png) · [Original fitted-count functions](https://github.com/precimed/mixer/blob/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b/precimed/mixer/utils.py)

A separate check used the authors' deposited real-data schizophrenia and intelligence results. The univariate 90%-heritability estimates are 9,700.91 and 11,209.71 variants. Their bivariate model reports 9,576.54 shared variants and 124.37 and 1,633.17 unique variants, respectively. The deposited bivariate fractions and counts sum to the two independent univariate totals to within 3.64 × 10⁻¹². The deposited Dice estimate is 0.916. Its AIC contrasts are +105.318 against minimum overlap and −0.687 against maximum overlap, so the table supports overlap but does not distinguish an interior optimum from the maximum by AIC. These are checks of the source tables. The original restricted schizophrenia and noncommercial intelligence summary-statistic payloads were omitted from this validation and from the public-input mirror. Researchers intending to use those raw inputs should follow the originating studies' conditions. [Published univariate results](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/usecases/mixer_real/SCZ_and_INT.fit.csv) · [Published bivariate results](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/usecases/mixer_real/SCZ_vs_INT.csv) · [Source input terms and citations](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/reference/sumstats/README.md)

## Runtime or input unavailable

**A missing MiXeR runtime, chromosome reference, trait file or fitted parameter file skips the corresponding project analysis.** Review the console and `WARNINGS.md`, restore the named inputs or verified user-local runtime, and retry using a fresh output directory. The adapter preserves the distinction between skipped and failed runs in `analysis-status.json`. Native architecture and replicate summaries can consume existing fitted JSON files. [Adapter setup and diagnostics](ADAPTER.md) · [Native model summaries](NATIVE.md)

## Reproduce the benchmark

Use the generation-specific restore commands in the two reference inventories to reconstruct the illustrated directory layout under `refs/`. The original image is available at the verified upstream release URL in the runtime receipt. Preserve that checksum when restoring the private runtime. The installer requires Linux, Python 3.11 or newer for the external verification scripts, and `unsquashfs`. It extracts the original runtime into a new user-owned prefix. It requires no system installation. [Benchmark data and source outputs](ORIGINAL-REFERENCES.json) · [Source files and published figure](ORIGINAL-SOURCE.json) · [Installation verifier](../../../tools/literature/mixer/original_install.py)

Set `scripts` to the project’s absolute `tools/literature/mixer` directory, `runtime` to an empty private user prefix and `jar` to the project JAR. Use a fresh working directory. Running both prune replicates fits and tests both traits independently, then fits and tests the pair, with seed 123, one core and the original optimization and evaluation defaults.

```sh
python3 "$scripts/original_install.py" --sif mixer.sif --runtime "$runtime" --work install
python3 "$scripts/original_run.py" --runtime "$runtime" --refs refs --bench benchmark --out original
python3 "$scripts/original_input_audit.py" --runtime "$runtime" --refs refs --bench benchmark --out inputs.json
python3 "$scripts/original_run.py" --runtime "$runtime" --refs refs --bench benchmark --skip-prepare --jar "$jar" --out packaged
python3 "$scripts/original_compare.py" --original original --packaged packaged --jar "$jar" --out comparison.json
```

The original tutorial's job file uses `python3.sif` in one invocation, whereas the release actually distributes `mixer.sif`. Use the latter and pass the extracted `libbgmg.so`. Preserve the pruned-fitting and unpruned-testing distinction, the replicate-specific univariate parameters for `fit2`, and the appropriate fitted JSON for each `test1` or `test2`. [Job source](https://github.com/comorment/mixer/blob/4960c85cb2a43e499b616dc16178becfe48203f8/usecases/mixer_simu/MIXER_SIMU.job)
