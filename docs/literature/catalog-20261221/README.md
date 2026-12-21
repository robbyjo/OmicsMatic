# Omics and GWAS tools in 250 papers

The default window spans 21 December 2023 through 21 December 2026. This sample includes 63 Nature, 102 Nature Genetics and 85 AJHG papers. The [paper list](papers.tsv) links every study to its source. The [use table](tool-uses.tsv) records 4,337 operations, 3,929 distinct paper–tool pairs and 1,036 tool labels. One label can cover several operations.

**Coverage and limits.** The [status table](implementation-status.tsv) links to a tested operation for 901 labels, including 502 native Java subsets and 399 adapters. They occur in 3,942 records. Check the operation and version for your study before using a result. The other labels include 15 missing implementations, 15 requiring review, three user exclusions, 63 external annotations, 23 aliases, eight lookups, four runtimes, three existing adapters and one export.

**Skipped analyses.** Read `WARNINGS.md` and the `next_step` column in `tools.tsv`. A successful catalog search only finds records. It does not execute the selected tools. Skip missing, excluded and unreviewed operations. For P087, use `loupe-tools prepare` to prepare the inputs. Supply your own licensed LoupeR 1.1.4 runtime and eligible 10x data for conversion. Validation of that export is pending. Cell Ranger remains excluded. MaxQuant searches remain pending. CIBERSORTx and Gurobi require user-supplied licenses.

## Find a study or operation

Use a new output directory for each command. Replace `omicsmatic.jar` with the path to the executable JAR.

```sh
java -jar omicsmatic.jar omics-catalog search --paper R050 --id quantreg --release 5.95 --out qr --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper P087 --id louper --out louper --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --status missing --out missing --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --status needs-project-review --out review --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --snapshot 20261220 --paper P022 --out previous --no-config --no-log
```

Read `observations.tsv` for how each tool was used and where to find the evidence. A blank version means this entry lacks a reported version. The [secondary evidence](version-evidence.tsv) preserves 157 citations, including seven disagreements. Check both sources before choosing a release. An unavailable catalog yields `SKIP3`. A bad option or malformed catalog yields `FAIL2`. Check the path or correct the input and retry in a fresh directory.

## Five new papers

| Study | What was checked | Remaining work |
| --- | --- | --- |
| [R048](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) | Cross-trait and cross-ancestry score construction and comparison | [Run shaPRS](../shaprs.md) for effect blending, panel selection and LD. [Use r2redux](../r2redux.md) for accuracy intervals and paired comparisons. [Build RapidoPGS-single weights](../rapidopgs.md) and check LD block coverage. [Combine scores with SMTpred](../smtpred.md) after checking LDSC estimates and sample IDs. |
| [R049](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087407/) | Adipose fatty acids, twin models and GWAS | [Estimate effective tests with poolr](../poolr.md) or check the reported GWAS threshold. The study matrix and estimator remain unavailable. [Fit the twin ACE models](../openmx.md) with Java or OpenMx. Individual TwinsUK records require separate access. |
| [R050](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256909/) | Quantile-specific score slopes | See the statistical limits below. |
| [R051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/) | X chromosome dosage compensation and effect-size models | The Zhang GENESIS mixture is distinct from software for genetic relatedness. The loo prior comparison is on supplement page 9. |
| [R052](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081281/) | Exome-based estimates of cancer heritability | Supplement page 10 names R optim with L-BFGS-B. A package list alone cannot establish individual functions or versions. |

### R050 quantile estimates

Use the [Java solver](../../../src/main/java/org/jlinalg/regression/QuantileRegression.java) with finite standardized residual phenotypes, a design matrix with a leading column of ones and a second column of standardized residual scores. Prepare residuals separately with the intended covariates. For quantiles 0.05 through 0.95 in steps of 0.05, call `QuantileRegression.fitExact(phenotype, design, i / 20.0)` for integers 1 through 19. Require `fit.converged()` before reading `fit.beta()[1]`. Check that the ordinary least-squares slope is well separated from zero before dividing by it.

The [grid test](../../../src/test/java/org/jlinalg/regression/QuantileScoreGridTest.java) compares slopes and ratios on synthetic data with exhaustive two-point fits. It also checks a tied optimum. This validates point estimates only. The study reports quantreg 5.95 without naming the solver. Its cohort estimates, bootstrap and trend tests remain unverified. **Do not use the independent-effect metafor fit for R050 trends.** These tests require the covariance between estimates at different quantiles.

## How this edition was made

[Review decisions and source hashes](review.json) link 99 records to article paragraphs and two to supplement pages. P004, P016, P076 and P078 preceded the new window. [P022](https://www.nature.com/articles/s41586-024-07559-x) studied individual RNA structures and fell outside the omics and GWAS scope. The 245 retained papers keep all 4,236 of their prior observations. Seven tested labels no longer occur in this sample. Their implementations remain available. Select `--snapshot 20261220` or `--snapshot 20261215` to search the earlier editions.

Run `python tools/literature/roll_catalog.py --edition 20261221` from the repository root to compare the checked-in tables with a fresh reconstruction. For verification against the original articles, supply `--sources DIRECTORY` and the source files under the exact local names in the review, including the P022 XML. Only this step requires `pypdf==6.12.0` to check normalized PDF text. The source checks use one-based paragraphs and PDF file pages. Run `python docs/literature/omics-catalog/verify.py --jar PATH --out check.json` with a new destination to compare searches in all three editions.
