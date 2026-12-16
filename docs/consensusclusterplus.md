# Cluster questionnaire items with ConsensusClusterPlus

Use `consensusclusterplus` to group environmental variables by how consistently they cluster across random subsamples. The columns are the items to cluster. Each row is an observation, usually a participant. The command runs the [original 1.50.0 package](https://bioconductor.statistik.tu-dortmund.de/packages/3.10/bioc/manuals/ConsensusClusterPlus/man/ConsensusClusterPlus.pdf) in R. Java verifies and tabulates cluster assignments, sampling coverage, stability curves and optional scores.

## First run

Create a tab-separated file with a unique `id` column followed by complete numeric item responses. For `--adjust age-sex`, the first three columns must be `id`, `age`, `sex` in that order. Use numeric age and sex coded 0 or 1. Supply at least three observations, or eight for adjustment. Each item must vary. The input may be gzip-compressed.

For a small runnable example, save the public R dataset as TSV from R.

```r
write.table(data.frame(id=rownames(USArrests), USArrests),
            "states.tsv", sep="\t", quote=FALSE, row.names=FALSE)
```

Run the first command below from a shell with Rscript on PATH. In Windows PowerShell, replace `"$(command -v Rscript)"` with the quoted absolute path to Rscript.exe. Use the same library, seed and options in the second command.

```sh
java -jar omicsmatic-0.4.1.jar consensusclusterplus --input states.tsv --rscript "$(command -v Rscript)" --max-k 3 --seed 2001 --reps 50 --out states-review
java -jar omicsmatic-0.4.1.jar consensusclusterplus --input states.tsv --rscript "$(command -v Rscript)" --max-k 3 --seed 2001 --reps 50 --scores-k 2 --out states-scores
```

With the tested R version, `area.tsv` gives 0.6883333 at k = 2 and 1.0 at k = 3. Review `consensus.pdf` together with the tables before choosing k. The second command illustrates a choice of two clusters. The command does not automatically infer an optimal number.

## Study settings and assumptions

[Namba et al.](https://www.nature.com/articles/s41586-025-10054-6) used questionnaire items from UK Biobank and Biobank Japan. The [public supplement, Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx) gives cohort-specific encodings. Recode categorical answers to the reported numeric scales before use. Handle missing values explicitly and document that decision. This implementation rejects incomplete records. Run each cohort separately.

```sh
java -jar omicsmatic-0.4.1.jar consensusclusterplus --input encoded.tsv --adjust age-sex --reverse coffee --max-k 10 --inner ward.D2 --final ward.D2 --reps 100 --item-fraction 0.8 --seed 1234 --rscript "$(command -v Rscript)" --out uk-review
```

* `--adjust age-sex` regresses each item on an intercept, age, sex, squared age and both age-by-sex terms. The default `none` uses the supplied values directly. Use `--reverse` with the exact coffee column for the UKB1 sign reversal. Omit that option for BBJ1.
* The distance is 1 minus Pearson correlation. The adapter passes this as a distance object to bypass the historical package's single-class matrix check on modern R. Subsampling draws items without replacement, keeping all observations. The original algorithm uses hierarchical clustering on each sample, then clusters the consensus dissimilarity.
* The study evaluated k = 2 through 10. Use `--max-k` of at least 3. The package's tracking plot fails when only k = 2 is available. Each draw must include at least the maximum k. It contains the item count multiplied by `--item-fraction`, rounded down.
* The study specified Ward clustering. The variant, stage-specific linkage rules, random seed, repetition count and fraction are not fully specified in the main Methods. The example shows our defaults. `--inner` and `--final` individually accept `ward.D2`, `ward.D` or `average`. Evaluate sensitivity and retain your settings.
* Add `--scores-k 4` after reviewing a four-cluster solution. The study used standardized first principal components. Our defaults use the oriented input values and correlation PCA. Use `--pc-source residuals` with adjustment to use the adjusted values, or `--pc-scale covariance` to center without scaling items. PC1 is oriented to correlate positively with the within-cluster mean of standardized, sign-corrected raw responses. An ambiguous orientation stops the fit. These are explicit implementation choices where the paper leaves details open.

## Outputs and warnings

| File | Interpretation |
| --- | --- |
| `assignments.tsv` | Cluster membership, dendrogram position, number of times sampled and mean consensus with other items in the same cluster. Singletons have NA for the last quantity. Compare the items themselves across k, since numeric cluster identifiers can change. |
| `consensus.tsv` | Once per unordered pair per k, the number of joint draws and the fraction of those draws that clustered the pair together. Never-drawn pairs have zero consensus in the package. Treat those zeros as missing evidence. Increase the fraction or number of repetitions if coverage warnings appear. |
| `cdf.tsv`, `area.tsv`, `consensus.pdf` | The cumulative distribution uses 100 equal-width bins of off-diagonal values. Delta starts at the area for k = 2. Subsequent deltas report the change divided by the preceding area. The PDF contains the original package plots. |
| `loadings.tsv`, `scores.tsv` | With `--scores-k`, signed PC1 loadings and participant scores standardized with the sample SD. A score outside ±3 SD is marked NA in that cluster only. Other cluster scores remain available. |
| `manifest.yaml`, `WARNINGS.md`, `runtime.log` | Inputs and hashes, selected options, R and package versions, RNG settings, study limitations and execution diagnostics. Keep participant-level files private. |

**SKIP3** means the input, executable or exact package is unavailable. Restore the input or use the installation instructions below where permitted. If installation is unavailable, keep the analysis skipped. **FAIL2** means the data, settings or fit failed. Check missing responses, variation, design rank, draw size and the displayed R diagnostic. For slow fits, increase `--timeout` from the default of 3,600 seconds. Retry in a fresh output directory. Failed or skipped analyses withhold result tables.

## Runtime and verification

Use a separate R library. With a compatible R and Bioconductor environment, install the dependencies and exact archived package through R. Make that library visible to the child Rscript through `R_LIBS_USER`.

```r
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("Biobase","ALL","cluster"), ask=FALSE, update=FALSE)
install.packages("https://bioconductor.org/packages/3.10/bioc/src/contrib/ConsensusClusterPlus_1.50.0.tar.gz",
                 repos=NULL, type="source")
stopifnot(packageVersion("ConsensusClusterPlus") == "1.50.0")
```

With Java on PATH, compare the JAR against direct package calls.

```sh
Rscript --vanilla docs/literature/consensusclusterplus/verify.R build/cli/omicsmatic-0.4.1.jar new-check
```

The [comparison record](literature/consensusclusterplus/comparison.json) covers USArrests and two synthetic panels matching the public item counts. The verifier uses a separate regression formula and checks principal components by eigendecomposition. Individual questionnaire data were unavailable, so this does not establish replication of the cohort assignments or later interaction tests.
