# Reproducing human colocalization analyses with HyPrColoc

[HyPrColoc](https://doi.org/10.1038/s41467-020-20885-8) asks which traits in a region may share one causal variant. OmicsMatic implements independent-trait inference in Java and supports a separate fit using the [original R package 1.0](https://github.com/cnfoley/hyprcoloc/tree/f0ad01957fbec8840a5c48843cb980d29b5e8a3c). The model allows one causal variant per trait in each region. Region choice, variant availability, priors and correlation assumptions affect the result.

## Analyze a region

Start with one region in one genome build. For the `aligned` profile use a tab-separated file with columns `chr pos ref alt effect_allele other_allele trait beta se`. Check strand, reference and effect alleles before combining studies. Use per-allele effects for quantitative traits, log odds for binary traits and positive standard errors in matching units. In this example `ICP` names the binary trait.

```sh
java -jar omicsmatic.jar hyprcoloc prepare --profile aligned --input region.tsv --build GRCh38 --out prepared
java -jar omicsmatic.jar hyprcoloc coloc --betas prepared/betas.tsv --ses prepared/ses.tsv --binary-traits ICP --out native
java -jar omicsmatic.jar hyprcoloc fit-original --betas prepared/betas.tsv --ses prepared/ses.tsv --binary-traits ICP --r-library /path/to/R/library --snp-scores true --out original
java -jar omicsmatic.jar hyprcoloc credible-set --scores native/snp-scores.tsv --threshold 0.95 --out sets
```

Use new output directories. Inspect `prepared/variants.tsv` for exclusions and `prepared/manifest.yaml` for the number of sign flips. Both input matrices must start with `variant`, then have identical trait headers and variant ordering. The two fits report clusters, regional probabilities and candidate variants in `results.tsv`. The R package rounds its summary probabilities to four decimal places. The SNP scores give conditional weights within a cluster.

**Warnings and next steps**

- **Correlated estimates.** The Java fit warns about independence. For overlap or trait correlation, use `fit-original` with measured `--trait-cor`, `--sample-overlap` and allele-oriented `--ld` matrices. Keep the same trait and variant axes. LD alone does not activate the correlated model.
- **Missing prerequisites.** Exit 3 (`SKIP3`) skips the fit. Restore missing files, supply `--rscript` and `--r-library`, or install the pinned R package where permitted. If installation is unavailable, leave that analysis skipped.
- **Invalid input.** Exit 2 (`FAIL2`) indicates a failed run. Read `WARNINGS.md` and `analysis-status.json`, fix the reported issue and retry in a new directory. Check nonpositive SEs and matrix ordering first.
- **No shared cluster.** Keep an original `None` result and its regional probability. A header-only SNP table may accompany it. For a truncated release, inspect `sets/clusters.tsv` and `reached_threshold`. Obtain additional source probabilities if the supplied mass falls short.

## What the papers support

### R002 · Molecular QTLs and GWAS

[Fair et al.](https://doi.org/10.1038/s41588-024-01872-x) used HyPrColoc for two analyses. The [workflow](https://github.com/bfairkun/ChromatinSplicingQTLs/blob/8ccd94865dd673c15b2d4b32e335a57fc038abd9/code/rules/Coloc.smk) uses nominal summary statistics in a 100 kb cis window for gene-wise analysis. The active `prepare --profile r002-gene` selects traits at adjusted permutation P < 0.01, collapses duplicate effect vectors and prepares the matrices for `fit-original --selection align --snp-scores true`. The GWAS-centered analysis uses 1 Mb windows, `prepare --profile r002-gwas` and the default regional-first selection. Select each window before preparing matrices. The paper does not specify a package version.

The [released SNP scores](https://github.com/bfairkun/ChromatinSplicingQTLs/blob/8ccd94865dd673c15b2d4b32e335a57fc038abd9/output/hyprcoloc_results/ForColoc/MolColocStandard/snpscores.txt.gz) recover all 59,171 members of 16,247 published 95% sets. At 50% the same groups select 24,528 members. At 99% the released data lack enough mass for 7,925 groups. These are checks of the published score lists. The original locus-wide association inputs are still required to refit the paper.

The runner also compares the authors’ preparation code with the Java profiles. It uses observed [FinnGen R12](https://www.finngen.fi/en/access_results) summary statistics around *LDLR* on chromosome 19, GRCh38 positions 11,080,000 through 11,140,000. Gene labels, permutation records, duplicated rows and allele reversals serve as format controls. The active gene profile retained 534 variants across four traits and the GWAS profile retained 527 across four. The older gene profile and the aligned format were checked separately. The gene control follows the authors’ default quantitative coding even though these FinnGen endpoints are binary. Its five-SNP 95% set has mass 0.97625. The independent Java inference controls use binary coding for the actual FinnGen endpoints.

The preparation checks capture the authors’ matrices just before fitting. They replace the model call with a matrix writer and load individual tidyverse components. A separate direct R comparison tests the fit. The authors’ historical gene-script exports remain unverified on their pinned stack. A previous run on a newer stack completed the fit but failed while reshaping scores and writing correlations.

### R034 · Metabolic traits and intrahepatic cholestasis of pregnancy

[Karjalainen et al.](https://doi.org/10.1038/s41586-024-07148-y) used HyPrColoc 1.0. [Supplementary Tables 12–13](https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx) distinguish regional association from support for a shared causal variant. This check reconstructs the seven single-metabolite comparisons. It tests the wider Table 4 intervals and their intersection with ±500 kb around each Table 12 lead. The focused window is a sensitivity analysis. The paper does not supply the complete fitted variant lists.

The preparer maps Table 4 intervals to GRCh38, checks the original NMR position, excludes ambiguous matches and orients effect estimates to [FinnGen R7](https://r7.finngen.fi/pheno/O15_ICP) ALT. It checks the lead beta, SE and P against Table 12. Both fits code ICP as binary. The table shows shared-cluster posteriors reported by the paper and returned by the original package. A dash means no shared cluster.

| Gene | Published | Wider interval | Focused interval | Focused candidate |
| --- | ---: | ---: | ---: | --- |
| GCKR | .9974 | .9974 | .9974 | rs1260326 |
| ABCG8 | — | — | — | — |
| ABCB11 | — | — | — | — |
| ABCB1 | .9064 | .8916 | .8916 | rs17209837 |
| CYP7A1 | .9866 | .9865 | .9865 | rs9297994 |
| SERPINA1 | .9881 | .9916 | .9916 | rs28929474 |
| HNF4A | .8152 | — | .8176 | rs1800961 |

The wider intervals reproduced six of seven cluster decisions. The focused intervals reproduced all seven, with four matches among five positive candidates. At *CYP7A1*, Table 13 names rs10107182 for the single metabolite. Both implementations selected rs9297994. The *HNF4A* result illustrates the sensitivity to region choice.

## Run the checks

Use Linux, Python 3.11 or later with assertions enabled, Java 21 and Rscript on PATH. The original adapter needs [HyPrColoc 1.0](https://github.com/cnfoley/hyprcoloc/tree/f0ad01957fbec8840a5c48843cb980d29b5e8a3c), its compiled dependencies and jsonlite. The comparison also uses readxl, data.table, dplyr, tidyr, readr, stringr, tibble and vroom. Keep the libraries accessible to `Rscript --vanilla`. The verified setup used R 4.6.2 with RcppEigen 0.3.3.9.3. Loading HyPrColoc warned that a Matrix import replaced the Rmpfr definition of `atomicVector`. The direct and packaged comparisons include this environment. An existing vroom build failed to load under that R version. Rebuilding vroom 1.7.1 in an isolated library resolved it. For a shared-object symbol error, rebuild the affected package for the active R and set `R_LIBS_USER` to its library.

From the repository root, use a new directory for each command. The [source helper](../../../tools/literature/human_panels/hyprcoloc_sources.py) downloads public aggregate statistics, supplementary data and three pinned author scripts. The [runner](../../../tools/literature/human_panels/hyprcoloc_check.py) verifies input hashes and executes the author preparation expressions.

```sh
python3 -B tools/literature/human_panels/hyprcoloc_sources.py --out sources
python3 -B tools/literature/human_panels/hyprcoloc_check.py --sources sources --jar omicsmatic.jar --library /path/to/R/library --out checked
```

Read `checked/comparison.json` for the JAR digest, controls, discrepancies with Table 13, fitted candidate IDs and numerical differences from [direct R](../../../tools/literature/human_panels/hyprcoloc_compare.R). The runner checks four matrix profiles, eight FinnGen model settings, the upstream example and separate original-package controls including correlated measurements. Across fourteen study fits per engine, the candidate, cluster and SNP order must agree with direct R. Conditional probability errors must be below 10⁻¹⁰. The native summary tolerance allows the original four-decimal rounding.
