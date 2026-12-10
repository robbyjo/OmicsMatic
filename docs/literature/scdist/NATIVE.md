# Native scDist inference and signed gene labels

`scdist summarize-pcs` estimates the distance between two conditions from fitted PC coefficients, standard errors and denominator degrees of freedom. The random-effects adjustment from the original fit carries through its exported coefficients. [Nicol et al. (2024)](https://doi.org/10.1038/s41467-024-51649-3) · [scDist 1.1.5 source](https://github.com/phillipnicol/scDist/tree/a198d22a2121474f5b0ebe53f2bd3c7d56fabb84)

```sh
omicsmatic scdist summarize-pcs --components fit/components.tsv --loadings fit/loadings.tsv --seed 2026 --out summaries
omicsmatic scdist dist-genes --genes summaries/genes.tsv --cluster Astrocytes --num-genes 3 --second-level exposed --out signed-genes
```

Use your fitted cluster and second factor level. `fit-original --export-loadings true` supplies the optional loadings. Its own `genes.tsv` can also go directly to `dist-genes`.

## PC inference

The component TSV has columns `cluster pc beta se df`. Use the coefficient for the contrast of interest and positive SE and df. The optional loading TSV has columns `cluster gene pc loading` and must contain every fitted PC for each gene in every cluster. PC indices are 1 through d. Both `1` and `PC1` are accepted. Incomplete, duplicate or invalid inputs return exit 2.

* The existing native ASH mixture optimizer fits a point mass at zero and zero-centered uniforms across the PCs in each cluster, using Gaussian likelihoods and the default FDR prior with null weight 10. `priors.tsv` gives the weights and interval endpoints.
* For each of 10,000 draws the command samples a mixture component and coefficient per PC. Conditional on a nonzero prior interval, the coefficient has a truncated normal distribution. The Euclidean norm of the sampled vector gives the posterior distance. `results.tsv` reports its median and type-7 2.5th and 97.5th percentiles.
* The Wald sum and maximum use squared standardized coefficients. In each of 100,000 null replicates, the command draws independent F values with numerator df 1 and each PC's denominator df and takes their sum and maximum. Strict exceedances give p-values of `(1 + count) / 100001`.
* `D.hat` is the **squared** distance diagnostic, the sum of `beta² − se²`. `--truncate true` sets negative values to zero. In 1.1.5, `D.se` is the square root of the nonnegative part of the sum of `4 × (beta² − se²) × se² + 2 × se²`. Its final term uses the second power of the SE.
* `--seed` defaults to 1. The Java stream begins at the fitted coefficients, processes clusters in Java string order and uses inverse CDF sampling. R's full fit consumes different draws during PCA and posterior sampling. Validation compares the resulting distributions.
* With loadings, `genes.tsv` reports the unshrunk signed gene projection `beta.hat = U × beta`. Loading columns and their coefficients must share the same component orientation.

## Signed gene rankings

`scdist dist-genes` takes `cluster gene beta.hat` and exports the data behind the original `distGenes()` plot. Stable ascending and descending ranks preserve input order at ties, including signed zero. The release calls the lowest signed effects `up` and highest `down`. The second assignment wins wherever the tails overlap. If the assay has fewer genes than the requested tail size, every row is labeled `down`. The historical expression `1:0` selects one position at each end when the request is zero, and the command records a warning.

Labels default to gene IDs. A separate one-column `--gene-names` TSV with header `gene` reproduces the original object's positional labels, including recycling a shorter vector. `--second-level` records the “Lower in” and “Higher in” annotations at the minimum and maximum effect plus a 10% outward margin. These tables give positions before plotting jitter or label collision adjustments. The P046 scripts use the release default of five genes per tail. The ED5c caption mentions the top three genes, and the figure displays twelve gene-expression UMAP panels. Use `--num-genes 3` to examine the sensitivity to selecting three genes at each tail. The historical figure’s exact label selection is unresolved. [Tagged plot source](https://github.com/phillipnicol/scDist/blob/a198d22a2121474f5b0ebe53f2bd3c7d56fabb84/R/plotting.R) · [P046 evidence](PAPERS.md)

In the scDist 1.1.5 comparisons, the largest absolute difference among the deterministic distance and Wald statistics was 5.69 × 10⁻¹³ across a measured 80-cell PBMC control, a 160-cell donor random-intercept model and an 80-cell near-null model. All 277 gene projections agreed within 1.69 × 10⁻¹⁴. The largest posterior quantile error was 0.0047 on the reference cumulative probability scale. All six null p-values fell within their Monte Carlo tolerances. All 495 gene rows across seven plot comparisons agreed in rank, color and label. [Qualification](NATIVE-QUALIFICATION.json) · [R reference](../../../tools/literature/scdist/native_reference.R) · [Packaged verifier](../../../tools/literature/scdist/native_qualify.py)
