# Original MendelianRandomization R analyses

The `mendelian-randomization` command runs original CRAN estimators on harmonized human GWAS summary associations. Each successful fit includes original S4 input and results, runtime versions, a model table and effect estimates. [CRAN package and manual](https://cran.r-project.org/package=MendelianRandomization) · [Historical releases](https://cran.r-project.org/src/contrib/Archive/MendelianRandomization/)

| Operation | Original constructor and estimator | Results |
|---|---|---|
| `ivw-original` | `mr_input` → `mr_ivw`, first-order weights, optional signed LD | IVW slope, uncertainty, heterogeneity and available F statistic. The single-instrument branch supplies a ratio estimate. |
| `egger-original` | `mr_input` → `mr_egger`, optional signed LD | Slope and intercept estimates, intervals and P values. The RDS also includes the original I-squared statistic. |
| `median-original` | `mr_input` → `mr_median`, independent variants | Simple, weighted or penalized weighted median with bootstrap uncertainty. Set seed and iterations for reproducibility. |
| `mvivw-original` | `mr_mvinput` → `mr_mvivw`, independent variants | Mutually adjusted exposure estimates. |
| `mvlasso-original` | `mr_mvinput` → `mr_mvlasso`, independent variants | Post-selection effects, regularized coefficients, lambda and an instrument retention table. |

P135 reports package 0.7.0 under R 4.2.1. It describes linkage pruning, IVW fixed or random effects based on heterogeneity, Egger and median sensitivity analyses, multivariable adjustment and MR-Lasso. The package's default IVW model uses an instrument-count rule. Select the explicit fixed or random model when applying the study's heterogeneity decision. MR-PRESSO has its own software and output. P177's simulation code uses `mr_input` and `mr_ivw` as comparators in TEMR evaluations and reports R 4.3.2. P239 describes cis-instrument IVW with residual LD and a single-instrument ratio. The P177 and P239 package editions are unspecified.

## Private installation

From the project root, use Python 3 to create a new library for each release.

```text
python tools/literature/mendelianrandomization/install_original.py --release 0.7.0 --library /path/to/new/mr070 --rscript /path/to/Rscript
```

The installer checks the original source SHA-256, resolves required dependencies and records direct-dependency versions in `mr-versions.tsv`. Use `--archive FILE` for a predownloaded release and `--repository URL` for a dependency snapshot. All three releases have GPL-2 or GPL-3 terms. Version 0.7.0 is R source. Versions 0.9.0 and 0.10.0 compile C++ using RcppArmadillo and need an appropriate compiler, including matching Rtools on Windows. Source dependencies such as gmp require development headers and shared libraries. Debian and Ubuntu provide these in `libgmp-dev`. If installation is restricted, point the analysis to an existing compatible library, or retain its explicit SKIP3 result.

| CRAN release | Source bytes | SHA-256 |
|---|---:|---|
| 0.7.0 | 1068215 | `cad7cc1b6964fc7d299864378694c5fd947caa83796a1958e581299796b854c7` |
| 0.9.0 | 1101173 | `368c20e55dffbe5712790cf9d91bcaeb59d13fe67835af4fc51bd24928ae7780` |
| 0.10.0 | 634064 | `0851e91f826424f20fd4a58348ffe161d147bdc091d24d676e14d4cd6180e13c` |

## Input and commands

```text
java -jar omicsmatic.jar mendelian-randomization ivw-original --input harmonized.tsv --ld signed-correlation.tsv --model fixed --require-version 0.7.0 --library /path/to/mr070 --rscript /path/to/Rscript --out new-ivw
java -jar omicsmatic.jar mendelian-randomization median-original --input harmonized.tsv --weighting penalized --iterations 10000 --seed 314159265 --out new-median
java -jar omicsmatic.jar mendelian-randomization mvlasso-original --input multiple-exposures.tsv --orientate 1 --out new-lasso
```

Single-exposure input columns are `variant_id`, `beta_exposure`, `se_exposure`, `beta_outcome` and `se_outcome`. Binary outcomes can use log odds ratios with corresponding standard errors. Effects use the scale supplied. If available, add both `effect_allele` and `other_allele`. Both betas in a row must use the same effect allele. Standard errors must be finite and positive. Harmonize alleles and resolve ambiguous variants before running the command.

The optional LD table has a `variant_id` column and variant-labeled matrix columns. The adapter aligns both axes by ID. Supply signed effect-allele correlations. Flipping an effect allele reverses both betas and the off-diagonal correlations involving that allele. Squaring correlations discards their signs. Rank deficiency can prevent the original estimator from fitting.

Multivariable input adds an `exposure` column with one row per instrument for every exposure. The outcome and optional alleles must agree across exposures within a variant. First appearance determines exposure and instrument order. `--orientate` is a one-based exposure index. Omitting `--lambda` uses the original multivariable lasso selection routine.

## Output and recovery

Read `WARNINGS.md` when an execution is skipped, fails or gives limited inference. **SKIP3** means an R executable, required package, input or chosen release is missing. Supply the missing file, use the installer, or set `--rscript` and `--library`. The environment alternatives are `MENDELIANRANDOMIZATION_RSCRIPT` and `MENDELIANRANDOMIZATION_R_LIBRARY`. **FAIL2** indicates invalid inputs or an original model failure. Check the diagnosis and original log; use a new output directory for each attempt.

`estimates.tsv` contains effect estimates, standard errors, intervals and P values. `model.tsv` preserves the original model and diagnostic fields. Unavailable values are recorded as NA. For example, original 0.7.0 has no F-statistic slot, while 0.9.0 and 0.10.0 provide it. A one-SNP ratio gives no between-instrument heterogeneity information. Multivariable lasso exports `lasso-variants.tsv` and `lasso-fit.tsv`. Load the same R package edition to inspect the complete `original-fit.rds` and `original-input.rds`.

## Public human reference and replay

The package includes 28 uncorrelated variants with LDL cholesterol, HDL cholesterol, triglyceride and coronary heart disease associations, plus six correlated variants with calcium, fasting-glucose and signed LD measurements. The CRAN vectors have no variant IDs, so the qualifier uses stable package-row labels. The lipid records preserve their reported alleles. [Waterworth and colleagues](https://doi.org/10.1161/ATVBAHA.109.201020) · [Burgess and colleagues](https://doi.org/10.1007/s10654-015-0011-z)

The original 0.7.0 archive contains the publicly released example data. Full readback of the following immutable reference matched the size and SHA-256 above.

```text
gcloud storage cp "gs://fhs-data/joehanes/omicsmatic/references/mendelianrandomization/cran-human-controls/MendelianRandomization_0.7.0.tar.gz#1796871323132262" MendelianRandomization_0.7.0.tar.gz
```

Run `tools/literature/mendelianrandomization/original_qualification.py --jar FILE --library DIR --release VERSION --rscript PATH --work NEW` to compare 16 packaged fits against complete original S4 result slots and user-facing numerical tables. Controls include model choice, linked and unlinked instruments, independently permuted LD axes, consistent allele flips, median bootstrap seeds, multivariable adjustment, lasso selection, singular-matrix failure and missing-runtime diagnosis.

## Paper-era R and numerical results

The 28-variant LDL–coronary heart disease IVW result was 2.834214 (SE 0.529799) on the supplied log-odds scale. The six-variant calcium–glucose IVW result was 2.244615 (SE 0.643196). Nine of the 15 signed correlations were negative. Flipping the coding of two variants and the corresponding LD signs preserved the linked slopes. The automatic three-exposure lasso retained 25 of 28 lipid variants. The fixed-penalty control retained 26. Results, including separate Egger intercepts and bootstrap standard errors, are in [the four-platform-and-package comparisons](ORIGINAL-QUALIFICATION.json).

Two additional runs restored the exact **interpreters** named in P135 and P177. The P135 comparison used the reported R 4.2.1 and MendelianRandomization 0.7.0. For P177, R 4.3.2 was paired with available package 0.9.0, since its authors did not identify an edition. Both reproduced all 16 reference fits. Across all six runs the adapter matched 96 direct R fits, 162 exported effect rows and 1,506 complete S4 result slots. Each run also checked singular LD (FAIL2) and an absent Rscript (SKIP3). [Historical versions, dependency inventories and exact results](ORIGINAL-PAPER-R.json)

On compatible Ubuntu 24.04 x86-64, the following commands restore the P135 pairing. The helper verifies a Posit DEB checksum, extracts it privately and relocates its shell front ends.

```text
python tools/literature/mendelianrandomization/original_study_r.py --r 4.2.1 --directory /private/new-r421
python tools/literature/mendelianrandomization/install_original.py --rscript /private/new-r421/Rscript --release 0.7.0 --library /private/new-mr070 --repository https://packagemanager.posit.co/cran/__linux__/jammy/2023-06-01
```

For the P177 pairing, use `--r 4.3.2`, `--release 0.9.0`, a separate R library and the 2024-03-01 snapshot at the same repository. These dated dependency snapshots were selected for qualification. The study publications do not provide dependency lockfiles. The installer validates the final package in a fresh R process so an already loaded older Matrix namespace cannot mask the installed version.
