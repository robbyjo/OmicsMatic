# Prism-style normality tests in Java

`column-normality` tests a column of independent numeric observations or already calculated residuals. It can run the same tests separately for each group in a CSV or TSV. The current source build includes four tests and runs without a Prism installation.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar column-normality \
  --input measurements.tsv --value residual --group experiment \
  --tests dagostino,anderson,shapiro,lilliefors --out normality-run
```

Build with `gradlew.bat executableJar` on Windows or `./gradlew executableJar` on Linux. Omit `--group` to analyze the entire column. Omit `--tests` to run all four. The output directory must be new. Preserve the experimental unit used in the study. For a paired comparison, supply within-pair differences when those are the quantities being assessed for normality. For a fitted model, supply that model’s residuals. The program uses the supplied values directly.

| Option | Quantity reported | Supported sample sizes |
|---|---|---|
| `dagostino` | D’Agostino–Pearson omnibus K² from skewness and kurtosis, with a two-degree-of-freedom chi-square reference | At least 8 |
| `anderson` | Anderson–Darling A² for a fitted Gaussian, with a finite-sample adjustment for the probability | At least 8 |
| `shapiro` | Shapiro–Wilk W with the Royston probability approximation | 3–4,999 in this command |
| `lilliefors` | One-sample Kolmogorov–Smirnov distance to the Gaussian fitted from the sample, with the Dallal–Wilkinson probability approximation | At least 5 |

The sample limits follow the documented Prism profile. Some historical editions used different limits. A small normality-test P value provides evidence against Gaussian sampling; the command leaves subsequent model selection to the analyst. [GraphPad methods](https://www.graphpad.com/guides/prism/latest/statistics/stat_choosing_a_normality_test.htm) · [Sample-size guidance](https://graphpad.com/guides/prism/latest/statistics/stat_qa_normality_tests.htm)

## Reading the results

`results.tsv` reports the sample size, test, statistic, P-value relation and status for every requested group/test combination. For Lilliefors, a relation of `>` and value of `0.1` means **P > 0.10**. Preserve that inequality when exporting results. The worked Prism tables label the Anderson–Darling statistic A²*. The three printed values agree with raw A², and their P values agree after applying the finite-sample correction. The Java table labels the statistic A².

**An unavailable test returns exit 2.** Open `WARNINGS.md` and check the affected rows. A short group may support Shapiro–Wilk while failing the eight-observation minimum for the omnibus test. A constant column cannot supply an estimated Gaussian distribution. Valid rows from other group/test combinations are retained. A malformed input, nonfinite value or existing output path also returns exit 2. Correct the named issue and choose a new output directory. The manifest records the inputs and output hashes.

## Comparison with published Prism results

The independent reference consists of the Babraham Institute’s worked Prism tables and their original teaching workbooks. The controls used 15 within-pair differences, 36 within-species coffee residuals and 105 within-country coffee residuals. The packaged Java command matched the reported statistics and the displayed probabilities or bounds in **all 12 comparisons**. For example, the 36-observation control gave K² = 0.2451 and P = 0.8846. The 105-observation control gave K² = 29.47 and P < 0.0001. The comparison was to the published Prism output. Software edition, settings and author data still matter when reproducing a study. [Worked tables, pp. 8, 10 and 34](https://www.bioinformatics.babraham.ac.uk/training/GraphPadPrism/GraphPad%20Prism%20Exercises%20Worked%20Answers.pdf) · [Numerical comparisons](literature/prism-columns/QUALIFICATION.json) · [Reference generations and restore commands](literature/prism-columns/REFERENCE-GCS.json)

The shared Java Shapiro–Wilk API now sorts its private sample copy before calling JDistlib. Previously, an unordered column could give a wrong answer or a range error. The regression test covers permuted observations, extreme changes of scale and preservation of caller input.

## What the 47 papers used Prism for

The paper browser records the reported edition, role and primary-text evidence for each paper. The source audit resolves 73 GraphPad-related method paragraphs and two unrelated references to an instrument and a deconvolution function. Nine papers name at least one of the four normality tests. Seven name GraphPad or Prism as the analysis software; P063 and P075 list multiple programs and leave the individual routine assignment open. Other papers used Prism for tasks such as unpaired tests, factorial or repeated-measures analysis, mixed models, survival, binding curves and plots. P081, for example, assigns violin plots specifically to Prism. [All paper roles and evidence pointers](literature/prism-columns/SOURCE-ROLES.json) · [Per-paper implementation crosswalk](literature/omics-2023-2026/prism-column-coverage.json)

The crosswalk lists existing Java methods for one-sample, independent or paired t tests, one-way ANOVA, correlations and rank tests where the paper supports that association. The project also has commands for independent one-way Tukey, Dunn and treatment-to-control Dunnett comparisons. Choose a component only when its model, pairing, adjustment and comparison family agree with the paper. Factorial or repeated-measures analyses, ROUT filtering, two-phase binding curves and the graphical workflows have separate requirements. [Tukey](vignettes/posthoc-comparisons.md) · [Dunn](vignettes/dunn-comparisons.md) · [Dunnett](vignettes/dunnett-control-comparisons.md)
