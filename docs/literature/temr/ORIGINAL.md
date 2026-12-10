# Original TEMR 0.1.0

`temr fit-original` runs the authors' R package for trans-ethnic Mendelian randomization on a single harmonized exposure–outcome pair. It returns target-population estimates from the original conditional likelihood and within-population IVW, Egger and selected regression results. P177 applied TEMR to 16 biomarkers and five diseases. The paper reports R 4.3.2. Its public simulator implements a separate likelihood with known generating effects and direct-pleiotropy terms. [P177 article](https://doi.org/10.1016/j.ajhg.2024.11.006) · [Original package](https://github.com/hhoulei/TEMR/tree/6566f33527c6e575aaced2840518c1a11aaa2957) · [Authors' simulations](https://github.com/hhoulei/TEMR_Simul/tree/b4cccda71ff1d2848184473cfdb2394e8d1dcbf9)

## Private installation

Use Python 3.12+, R, MASS and stats4. The installer retrieves the authors' September 2024 package at commit `6566f33527c6e575aaced2840518c1a11aaa2957`, checks source archive SHA-256 `62d3dd0154bfadc6ef4401ff08204d9c2db021aedb4adcdda603f949562fdea1`, and installs into a new user-writable R library. It records hashes for the installed namespace, lazy-load database, package metadata and loader. The authors explicitly document private GitHub installation. The package's `DESCRIPTION` gives `License: 1.1.0`; the pinned tree contains no conventional license grant. The simulation repo also contains no license file. The source and installed runtimes remain available directly from their original authors. [Authors' install instructions](https://github.com/hhoulei/TEMR/blob/6566f33527c6e575aaced2840518c1a11aaa2957/README.md) · [Package metadata](https://github.com/hhoulei/TEMR/blob/6566f33527c6e575aaced2840518c1a11aaa2957/DESCRIPTION)

```sh
python3 tools/literature/temr/install_original.py --library "$HOME/tools/temr-0.1.0"
export TEMR_R_LIBRARY="$HOME/tools/temr-0.1.0"
java -jar omicsmatic-0.4.1.jar temr fit-original \
  --instruments harmonized.tsv --populations EAS,AFR,AMR,EUR \
  --method CG --out target-estimates
```

`--rscript` or `TEMR_RSCRIPT` selects an Rscript executable. The private library and its `TEMR-source.properties` receipt must remain together. Keep original alleles, outcome/exposure scaling, participant definitions and ancestry group names with the harmonized data. The command consumes previously selected, matched instruments.

To use the study's R version on Ubuntu 24.04 x86-64, the optional helper checks the Posit package SHA-256 `ddde96383dfd46d9203c70564b6ea41c0279419cdf5a7938428fb58bfcda47d1` and relocates its shell launchers to a private prefix. Its compiled R, MASS and stats4 remain the distributed files. This installation uses `dpkg-deb` without elevated privileges. [R 4.3.2 Ubuntu package](https://cdn.posit.co/r/ubuntu-2404/pkgs/r-4.3.2_1_amd64.deb)

```sh
python3 tools/literature/temr/install_original_r432.py --directory "$HOME/tools/R-4.3.2-private"
python3 tools/literature/temr/install_original.py --r "$HOME/tools/R-4.3.2-private/bin/R" \
  --library "$HOME/tools/temr-paper-library"
export TEMR_RSCRIPT="$HOME/tools/R-4.3.2-private/bin/Rscript"
export TEMR_R_LIBRARY="$HOME/tools/temr-paper-library"
```

## Inputs and options

Supply tab-separated columns `snp`, `population`, `effect_allele`, `other_allele`, `beta_x`, `se_x`, `beta_y`, `se_y`. Each SNP must occur once per population, with both associations coded for the same ordered alleles. Use independent instruments and positive finite standard errors. The order in `--populations` is the order supplied to R. The last is the auxiliary population. Pass `--rho FILE` for an explicit labeled correlation matrix with header `population` followed by those population names and rows in matching order. Otherwise the original estimates correlation from the instrument statistics. With published rounded matrices, `--rho-decimals 9` declares their recorded precision. The R routine receives the supplied matrix entries unchanged. A smallest eigenvalue within the declared rounding bound triggers a warning.

The default optimizer is CG, as in the original documentation. The command can pass BFGS, Nelder-Mead, L-BFGS-B, SANN or Brent. Use `--seed` with stochastic SANN; the default is 177. The original lists Brent, but its call to `stats4::mle` omits finite bounds, so Brent fails on the qualification data. The normal R path uses `--timeout-seconds 3600` by default.

## Outputs and warnings

- `temr.tsv` has one row per target, carrying the package's beta, signed likelihood statistic and p-value. The original statistic is twice the fitted minus null negative log-likelihood, so stronger fits return negative values. R calculates P from the negated statistic. The original target result has no standard error or confidence interval.
- `population-estimates.tsv` contains all four values (beta, SE, statistic and p-value) for each population's IVW, Egger and final selected estimate. The original package uses the Egger intercept test at 0.05 to choose its within-population result. These SEs and p-values belong to the regression identified in the method column.
- `original.rds` contains the complete, unmodified R return object and `runtime.tsv` identifies R, TEMR, MASS and stats4. A returned p-value of zero is preserved as printed by R and flagged as below its numeric resolution.
- **SKIP3** records an unavailable Rscript, required R package or source-verified private library. If installation is prohibited, keep the analysis skipped. Otherwise restore the indicated prerequisite and use a new output directory. **FAIL2** records invalid harmonization or a failure inside the original model. Read `WARNINGS.md` for the underlying cause. Two instruments left the Egger intercept test without residual degrees of freedom, a constant exposure made its regression singular, and a fully correlated input produced a nonfinite initial likelihood in the controls. Use estimable, independently harmonized instruments and review the source correlation before interpreting a conditional fit.

## Independent qualification

We qualified the published R version (4.3.2, MASS 7.3-60, stats4 4.3.2) and a second environment (R 4.6.2, MASS 7.3-65, stats4 4.6.2), both with TEMR 0.1.0. In each environment nine successful packaged scenarios matched all 348 returned fields against independent direct execution, with zero numerical difference in both the exported tables and the complete R object. Both environments also reproduced four original model/optimizer failures and two missing-prerequisite skips. The largest cross-version target beta change was 6.79 × 10⁻⁸ in the documented example. [Paper-version results](ORIGINAL-R432-QUALIFICATION.json) · [Second R environment](ORIGINAL-QUALIFICATION.json)

A seeded copy of the package's documented five-population example yielded all four target estimates and three 5×4 within-population result matrices. The two- and four-population controls used the authors' actual simulation generators at commit `b4cccda71ff1d2848184473cfdb2394e8d1dcbf9`, archive SHA-256 `cc5c95073659eee48ae85b7cea43b6bb0872c296c1dc29f30e6659fe77a8f8aa`. We independently invoked the original simulation likelihoods using their generating nuisance effects. The generators supply outcome SEs and omit exposure SEs. For the separately labeled package comparisons on the generated data we supplied exposure SE = 0.02.

| Simulation | Instruments | Generating target effect | Authors' simulation likelihood | TEMR with supplied rho | TEMR with estimated rho |
| --- | ---: | ---: | ---: | ---: | ---: |
| Two populations | 40 | 0.18 | 0.177133 | 1.82751 | 0.672016 |
| Four populations, first target | 100 | 0.15 | 0.154920 | 0.162482 | 0.152539 |

The simulation likelihood uses the known nuisance effects and its own instrument uncertainty construction. The package estimates the nuisance regression effects, uses the supplied exposure SEs in its Wald-ratio calculation and squares its computed variance term again in the working covariance. These are distinct computations. The package's absolute effect discrepancies on these generated controls are preserved. Across the nine successful seeded package controls, 13 of the 16 target p-values were printed as zero by R. The finite signed statistics remain available in the TSV. The controls also exercise the significant-intercept branch, estimated versus supplied correlation, an unestimable two-instrument regression, a singular supplied correlation, stochastic optimization and the unsupported finite-bound Brent call. [Detailed test receipt](ORIGINAL-QUALIFICATION.json)

```sh
python3 -B tools/literature/temr/original_qualification.py direct \
  --library "$TEMR_R_LIBRARY" --work validation
python3 -B tools/literature/temr/original_qualification.py verify \
  --library "$TEMR_R_LIBRARY" --work validation --jar "$JAR" \
  --jar-sha256 "$JAR_SHA256" --receipt qualification.json
```

When using the optional private paper-version R, add `--rscript "$TEMR_RSCRIPT"` to both qualification commands. The verifier compares every returned numeric field both in the original R object and through the exported TSVs. The qualification does not assign the published study's causal-effect results to these simulated inputs.
