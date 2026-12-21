# Trait evidence and clustering

| Study question | Workflow |
| --- | --- |
| Which cell types show enrichment of association signals? | [PHM](literature/trait-evidence/PHM.md) |
| How are phenotypes coded for a PheWAS or an exome association study? | [PEACOK](literature/trait-evidence/PEACOK.md) |
| Which tumor alterations count toward a burden or co-mutation matrix? | [OncoKB](literature/trait-evidence/ONCOKB.md) |
| How much does a trans predictor add to a cis model? | [Nested regression](#nested-regression) |
| How much of the association goes through a mediator? | [Mediation](#mediation) |
| How do I cluster partially observed variant profiles? | [Imputation and clustering](#imputation-and-clustering) |
| How can I estimate marker signal relative to noise? | [Marker mixtures](#marker-mixtures) |
| Does a gene–environment score improve prediction? | [Score permutations](#score-permutations) |

**Check WARNINGS.md before using results.** SKIP3 means an input, program or package is unavailable. Restore it or install the named version if permitted. Otherwise leave that step skipped. FAIL2 means an invalid input or failed computation. Inspect the diagnostic, correct the problem and choose a new output directory. Never use partial results from a failed run. Keep individual records private and supply any necessary licenses yourself.

## Nested regression

The [coTWAS study](https://doi.org/10.1038/s41588-026-02646-3) describes maximum likelihood and cites car 3.1-5. Its [common-gene script](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP12.MLE/GTEX_COMMON_GENES_latest_update.R#L107-L112) and [unique-gene script](https://github.com/fabiana1rossi/coTWAS/blob/088fed14499626694aec303f6924164674c54a3a/STEP12.MLE/GTEX_UNIQUE_GENES_updated.R#L88-L89) extract nested F tests from R's `anova`. The Java command reports both comparisons. Use the same individuals for both models and one table per tissue and gene. Supply finite numeric columns with explicit indicators for categorical variables. An intercept is included.

```sh
java -jar omicsmatic.jar study-stats car --input predictions.tsv --outcome logTPM --adjust age,sex,cis --add trans --out trans-added
```

This simplified design adjusts for age, sex and cis prediction. Include all study covariates for a replication. Use `--add cis,trans` and omit cis from the adjustment list for the joint test. In `anova.tsv`, F compares the change in residual sum of squares per added coefficient with the full-model residual mean square. The P value uses the corresponding numerator and residual degrees of freedom. `results.tsv` instead reports the maximum-likelihood ratio and asymptotic chi-square P value. The two P values can differ even with identical fitted values. Check `coefficients.tsv` and `fitted.tsv` for the model terms and row order.

## Mediation

The [ancestry and driver burden study](https://doi.org/10.1038/s41588-025-02371-3) used two linear models with shared covariates and 500 bootstrap draws. The Java command expects columns `exposure`, `mediator`, `outcome` and any numeric adjustment columns. For a continuous exposure, specify a meaningful contrast inside its observed range.

```sh
java -jar omicsmatic.jar study-stats mediation --input observations.tsv --adjust age,sex,purity --control 0 --treat 1 --sims 500 --seed 1998 --out mediated
```

The indirect effect is the exposure contrast times the product of the two pathway coefficients. The direct effect uses the exposure coefficient conditional on the mediator. Their sum gives the total. The proportion is indirect divided by total. No interaction or sample weights are fitted. The example seed is a reproducibility choice. The implementation follows [mediation 4.5.0](https://github.com/cran/mediation/blob/4.5.0/R/mediate.R) with ordinary row resampling, R 4.x Mersenne Twister and rejection sampling. It writes each replicate to `draws.tsv` and type 7 percentile intervals and two-sided sign frequencies to `results.tsv`. Temporary index storage uses four bytes per observation per draw.

**Interpretation limits.** A total-effect interval spanning zero makes the proportion unstable. Ratios can exceed one or be negative. A P value of zero is possible with finite resampling. Correct for multiple testing across the intended family. A singular bootstrap fit fails the entire analysis. Assess confounding and the causal assumptions separately.

## Original R packages

Use an isolated R library with its path in `R_LIBS_USER`. Install only where permitted. The version checks use R's packageVersion output. We used R 4.6.1 with the following versions. Choose the package for the operation you need. car and mediation are only needed to compare the Java calculations with R.

```r
install.packages(c("remotes", "jsonlite"))
versions <- c(ClustImpute="0.2.4", NbClust="3.0.1", factoextra="2.2.0",
              mclust="6.1.4", GxEprs="1.2", mediation="4.5.0", car="3.1-5")
for (p in names(versions)) remotes::install_version(p, version=versions[[p]], upgrade="never")
```

Source installations can require compilers. Pass a path to Rscript for each adapter. Use `--timeout-seconds` to change the 3,600-second limit. Each input must have one distinct `id` per row. Supply numeric columns and tab separators. Only ClustImpute accepts the literal missing value `NA`. Keep the original row order and record your seed. Defaults are reproducible choices unless the study gives a seed.

## Imputation and clustering

The [diabetes study](https://doi.org/10.1038/s41586-024-07019-6) used cardiometabolic z-scores, one index variant per row. The article does not fully specify initialization and tuning. Run the following sequence for a specified number of clusters. Compare the vote distribution over candidate counts and repeat imputation for alternatives if needed.

```sh
java -jar omicsmatic.jar study-stats clustimpute --input z.tsv --rscript /path/to/Rscript --clusters 8 --iterations 10 --seed 150519 --out cluster
java -jar omicsmatic.jar study-stats nbclust --input cluster/imputed.tsv --rscript /path/to/Rscript --max-clusters 12 --out indices
java -jar omicsmatic.jar study-stats factoextra --input cluster/imputed.tsv --rscript /path/to/Rscript --out pca
```

- [ClustImpute](https://cran.r-project.org/package=ClustImpute) returns assignments and Euclidean distances to centroids, completed profiles and cluster centers. The adapter checks that all observed cells are unchanged.
- [NbClust](https://cran.r-project.org/package=NbClust) uses Euclidean k-means from two clusters through the requested maximum. Review `indices.tsv` and any tied votes. The paper describes 27 indices. Version 3.0.1 with `index="all"` returned 26 indices on the validation data, of which 23 gave in-range numeric votes. Graphical and invalid recommendations do not cast numeric votes.
- [factoextra](https://cran.r-project.org/package=factoextra) extracts individual coordinates, variable coordinates and eigenvalues from centered and scaled `prcomp`. Signs of principal axes may change with the numerical library. Exclude constant features before fitting.

## Marker mixtures

```sh
java -jar omicsmatic.jar study-stats mclust --input cells.tsv --rscript /path/to/Rscript --seed 220224 --out markers
```

The [Java alternative](literature/marker-mixture.md) accepts the same cell and marker columns and supports an optional summary-only run.

Supply a row per cell and a column per marker from the expression assay. The [published figure code](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/FigureS1.Rmd#L23-L33) sets this seed once. [mclust](https://cran.r-project.org/package=mclust) fits two components to each marker. The command assigns each cell, takes the larger empirical mean as signal and the smaller as noise, and reports the ratio and log2 ratio. Inspect `assignments.tsv` for posterior probabilities. Check warnings and raw means when a ratio or logarithm is undefined. No offset is added.

## Score permutations

```sh
java -jar omicsmatic.jar study-stats gxeprs --input scores.tsv --family quantitative --iterations 1000 --rscript /path/to/Rscript --out permute
```

Use columns `id outcome environment additive interaction` followed by optional numeric covariates. The last two named columns contain the additive score and G×E score. Supply the score before multiplying by exposure. The [original quantitative](https://github.com/cran/GxEprs/blob/1.2/R/summary_permuted_quantitative.R) and [binary](https://github.com/cran/GxEprs/blob/1.2/R/summary_permuted_binary.R) routines permute score values for the interaction term, with the marginal score fixed. Choose `--family binary` for 0/1 outcomes. The binary design includes a squared exposure term. The adapter constructs aligned sequential keys because the original merge uses family ID alone. It preserves the package's strict comparison and uncorrected empirical P value. Increase iterations to resolve small P values. The [study](https://doi.org/10.1038/s41586-025-10054-6) reports additional prediction metrics that require the original evaluation design.

## Comparison results and replication limits

Run the following from the repository root with empty output paths, a Java 17 or newer executable and the R library above. The second check needs Python with openpyxl. It reads two public supplements from PMC. Use `--local DIRECTORY` to read predownloaded copies matching the [file hashes and comparison results](literature/trait-evidence/COMPARISONS.json).

```sh
Rscript --vanilla tools/literature/trait_evidence/evidence_checks.R /path/to/java omicsmatic.jar new-controls
python3 tools/literature/trait_evidence/public_tables.py --jar omicsmatic.jar --rscript /path/to/Rscript --out new-tables
```

The controls use seeded test data. All four nested comparisons matched the R statistics within 3 × 10⁻¹³. The largest absolute difference across 1,000 mediation draws with two contrasts was below 2.5 × 10⁻¹⁵. All four GxEprs permutation frequencies matched exactly. The clustering checks compare assignments, 43 imputed cells in 123 profiles, distances, centroids, index votes, PCA results, and four markers with 123 observations each.

In [diabetes Tables 6 and 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx), all eight cluster counts matched across 1,289 distinct variants. The first two axes explained 72.65% in a separate PCA on the eight cluster profiles for 37 traits in Table 7. Repeating the paper's variant-level analysis requires the full matrix of individual variant z-scores.

In the 20 selected rows of [Table S25](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx), the reported G×E model's R² exceeded baseline in all 11 within-population comparisons and eight of nine cross-population comparisons, with one tie at reported precision. Median differences were 0.0013 and 0.0010, respectively. The table is a selection of reported findings. It cannot establish performance across all traits, reconstruct the permutation inputs or refit the scores.

The GTEx, mediation and marker controls test the statistical operations on independent inputs. Rebuilding those participant-level results requires the original measurements, covariates, preprocessing and analysis choices.
