# Quantitative joint gene tests with REGENIE predictions

For [fixed five-predictor masks](regenie-five-joint.md), select a source bin for variance tests. **Check dependent masks.** Tied pivots can change SBAT and GENE_P. Compare the retained columns with upstream --sbat-verbose before interpreting sensitive results.

Use `regenie-tools --method rgc-java` to test a gene across functional masks and allele-frequency bins for one quantitative trait. Start with a matched leave-one-chromosome-out (LOCO) fit and autosomal PLINK BED hard calls. The Java step runs offline. Use the [original fit adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) for step 1.

**Check the fit before interpreting a score.** Confirm the trait, transformation, assembly, participant IDs, covariates, counted allele and LOCO scale. A sealed model provides file hashes. Direct LOCO inputs require your own provenance checks. `--allele-order last` uses the last BIM allele as reference and counts the first. Reversing them can change both singleton membership and the genes analyzed.

## What the P207 example tests

[Ziyatdinov and colleagues, AJHG 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480795/) evaluated SBAT on 73 quantitative phenotypes with REGENIE 3.0. Their four nested classes use predicted loss of function alone (M1), then add missense variants called damaging by all five predictors (M3), at least one predictor (M4), or all missense variants (M2). The five bins are singletons and cumulative alternate allele frequencies up to 0.001%, 0.01%, 0.1% and 1%.

The simulated example supplies artificial categories. In a study, provide reviewed annotations and define the sets yourself. The software does not assign pathogenicity. It does not reproduce UK Biobank results, conditional common-variant selection or the historical release. The validation target for the joint outputs is [REGENIE 4.1.3](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Joint_Tests.cpp).

| Example output for set Z | Count | Interpretation |
| --- | ---: | --- |
| ADD-BURDEN-ACAT | 20 | Every valid mask and bin enters the Cauchy combination, even when two dosage vectors coincide. |
| ADD-BURDEN-SBAT | 4 | Four independent columns survive pivoted QR for the two constrained fits. |
| ADD-BURDEN-SBAT_M1 | 2 | The M1 subset has two independent columns. |
| GENE_P | 4 | Four component tests contribute. M1 has the strongest individual mask statistic. |

## Inputs and commands

Use the same [quantitative prediction inputs](regenie-qt.md) and [annotation and set files](regenie-burden.md) as for burden testing. Only additive max masks are supported. Supply `--min-mac`, `--aaf-bins` and a single `--vc-max-aaf`. Cutoffs are fractions. The latter cutoff joins the burden bins if absent. Supply up to 12 distinct numerical bins in total, plus the automatic singleton bin. The default ultra-rare collapse threshold is 10. See [variance-component details](regenie-vc.md) and [upstream options](https://rgcgithub.github.io/regenie/options/).

The [verifier](../../tools/literature/regenie_sbat/verify.py) prepares these temporary inputs and runs the commands. Replace the example paths and JAR name for your analysis. Use a fresh output directory each time. For files shared with Cygwin, use LF line endings.

```sh
java -jar omicsmatic.jar regenie-tools --method rgc-java --genotypes example_3chr --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --vc-max-aaf 0.5 --vc-mac-thr 10 --aaf-bins 0.5 --sbat-draws 10 --out java-r010 --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method rgc-java --genotypes rare --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list sets.txt --annotations annotations.txt --masks masks.txt --vc-max-aaf 0.01 --vc-mac-thr 10 --aaf-bins 0.01 --sbat-draws 10 --out java-overlap --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method rgc-java --genotypes rare --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list study-sets.txt --annotations study-annotations.txt --masks study-masks.txt --vc-max-aaf 0.01 --vc-mac-thr 10 --aaf-bins 0.00001,0.0001,0.001,0.01 --sbat-draws 10 --out java-study --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method rgc-java --genotypes example_3chr --model model --genome-build b37 --phenotype-columns Y1 --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --vc-max-aaf 0.5 --vc-mac-thr 10 --aaf-bins 0.5 --sbat-draws 10 --out java-sealed --no-config --no-log
```

## Read the results

1. Inspect `burden/membership.tsv` and `variance/membership.tsv` alongside both `excluded.tsv` files. Carried singletons can exceed a literal frequency cutoff. The two marginal directories contain their own `results.tsv` files. Their algorithms and exclusions follow the respective standalone methods.
2. Read `sbat.tsv` to see sparse and dense columns, dependence decisions, unconstrained coefficients and both signed fits. Sparse columns with at least half zero dosages retain imputed values. Dense columns are covariate-adjusted and rescaled. The rank threshold is relative to the leading pivot at 1e-7. Ties and near dependence can affect mask selection. The coefficients refer to this design and standardized LOCO residuals.
3. The two [nonnegative least-squares fits](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/NNLS.cpp) use opposite trait directions and the same unrestricted residual variance. `weights.tsv` gives each chi-bar-square mixture mass and both raw statistics. The tail omits the mass at zero. The stronger direction supplies `BETA_SBAT`, with ties favoring the negative fit.
4. In the top-level `results.tsv`, CHISQ is the equivalent one-degree-of-freedom statistic and LOG10P is minus log10 of the p-value. EXTRA reports the rank for SBAT and the number of inputs for each ACAT. Exact mask names M1, LoF and pLoF also receive subgroup tests. A sole named group gets its suffix once.
5. Audit `components.tsv` for the inputs to each combination. GENE_P combines available ACATV-ACAT, BURDEN-ACAT, SBAT and SKATO-ACAT results with equal weights. POS and NEG contribute through SBAT only. The RGC strategy uses the Cauchy SKAT-O combination. Use `vc-java` for integrated SKAT-O. STRONGEST_MASK compares individual burden, ACAT-V and Cauchy SKAT-O scores within the all-mask group.

## Warnings and recovery

**INCOMPLETE GENE TESTS** means at least one group was omitted or combined fewer than four tests. Check each GENE_P input count, the two exclusion files and WARNINGS.md. A group needs a valid marginal burden. If no group passes, the analysis fails.

**NUMERICAL SBAT WEIGHTS** flags numerical integration or subset sampling. The implementation uses analytic orthant probabilities up to dimension three, quadrature in dimensions four and five, and a deterministic antithetic Sobol rule above five. For each subset size, all subsets are enumerated if their count fits `--sbat-draws` (default 10, range 1–1024). Otherwise the analysis samples subsets using a shared seeded stream (default 17). Keep set order fixed for replay. Increase the draw count and vary the seed to check sampling sensitivity. The upstream integrator differs. Confirm sensitive results there, especially for high rank or nearly dependent masks.

**SKIP3** means a prerequisite is missing. Restore the named input or obtain the runtime where permitted. **FAIL2** means the analysis failed. Check model integrity, inputs, rank, options and memory, then retry in a fresh directory. The Java path requires rank 1–35 and positive residual degrees of freedom. Use the upstream method for unsupported settings, including custom groups and binary traits. Failed runs with a writable output directory retain the warning and status files and withhold result tables.

## Reproduce the comparison

```sh
python tools/literature/regenie_sbat/verify.py --jar /path/to/omicsmatic.jar --regenie /path/to/regenie
```

Use Python 3.10 or newer and Java 17 or newer. On Windows supply `--cygwin-bin C:/cygwin64/bin` for a Cygwin build. The [comparison record](regenie-sbat/RESULTS.json) covers ten simulated cases, 471 score rows including 168 joint rows and 24 GENE_P results, and 70 retained coefficient records. The strong-signal case refits step 1 and reaches a GENE_P LOG10P above 200. The verifier checks selected columns, directions, both selected and unrestricted coefficients, mask labels, strongest masks, sample counts, and 13 matching tables for direct and sealed inputs. It also exercises changed and missing inputs. Printed values use 5.1e-6 relative tolerance or 1e-10 absolute (1e-9 for coefficients). SBAT and GENE_P allow 0.001 absolute for LOG10P and 0.005 for CHISQ. The largest measured absolute differences for those joint tests were 0.000741 and 0.001652 respectively.
