# Parallel analysis of genetic traits

Use `genomicsem-tools parallel` to check how many dimensions of a genetic covariance matrix stand out from the noise expected under multivariate LD score regression. The native Java calculation produces principal component (PCA) eigenvalues, simulated thresholds, Kaiser–Meyer–Olkin (KMO) diagnostics and a scree plot. An optional R backend adds the one-factor minimum residual (MINRES) calculation used in the [metabolic syndrome study P150](https://www.nature.com/articles/s41588-024-01933-1).

**Check the matrix pair before running.** Supply the actual covariance of the estimated variances and covariances, including shared sampling errors. The standard errors of individual genetic correlations cannot provide it. Without this matrix use the observed-only command below and leave the retention count unresolved.

## Use existing LDSC output

Run [multivariate LDSC](multivariate-ldsc.md) with `--stand true` to request standardized output. Review the LD reference, aligned alleles, marker sets, block boundaries and warnings first. Use a new directory for each analysis.

```sh
java -jar omicsmatic.jar genomicsem-tools ldsc --traits traits.tsv --ld ld --wld weights --blocks 200 --stand true --out joint
java -jar omicsmatic.jar genomicsem-tools parallel --covariance joint/S.tsv --sampling joint/V.tsv --replicates 500 --percentile 0.95 --seed 42 --diagonal true --out principal
```

Both input files are tab-separated square matrices. Their first column is `id`. Row labels must match column labels in order. Supply two to 24 unique traits, with no colons in their names. For S with traits A, B and C, V has six labels in order.

```text
A:A  A:B  A:C  B:B  B:C  C:C
```

The order is the lower triangle read by column, with the diagonal included and each label written in trait order. Pass S and V together or S_Stand and V_Stand together. A matching size cannot establish a shared scale or provenance.

## Run the factor analysis used for P150

```sh
java -jar omicsmatic.jar genomicsem-tools parallel --profile p150 --covariance joint/S_Stand.tsv --sampling joint/V_Stand.tsv --replicates 1000 --percentile 0.95 --diagonal true --seed 42 --fa true --rscript /path/to/Rscript --out factors
```

The [published analysis code](https://zenodo.org/records/13137680) used standardized input, 1,000 simulations, the 95th percentile, both full and diagonal sampling covariance, and both PCA and factor analysis. These settings produce four modes. The example seed is ours. The authors did not give one in the archived call.

* `--profile current` follows the [pinned GenomicSEM paLDSC calculation](https://github.com/GenomicSEM/GenomicSEM/blob/da95d431a4709693d07eae55e172ade55526948b/R/paLDSC.R). It preserves the observed variances in the null mean. Defaults are 500 simulations, percentile 0.95, seed 1 and full V.
* `--profile p150` requires unit diagonal S and sets the null mean to the identity. Its defaults are 1,000 simulations and both sampling models. **Request `--fa true --rscript PATH` explicitly** to calculate the reported factor branch. Without these options it runs PCA only.
* `--rscript PATH` selects [MASS sampling](https://github.com/cran/MASS/blob/master/R/mvrnorm.R). For FA, the adapter additionally uses Matrix to find a nearby positive definite correlation matrix for each observed and simulated input. It calls psych with one factor, MINRES extraction, no rotation and no squared multiple correlation initialization. These eigenvalues differ from PCA. The study's subsequent rotated exploratory models are a separate analysis.
* `--diagonal true` adds a second simulation using only the sampling variances. Both models perturb the diagonal of each simulated matrix. The full covariance is checked first. FA uses fresh draws after PCA. `--timeout` sets the R time limit in seconds, default 3,600.

## Inspect observed scores without a sampling matrix

```sh
java -jar omicsmatic.jar genomicsem-tools parallel --covariance rounded.tsv --observed-only true --out observed
```

Add `--fa true --rscript PATH` to include observed factor eigenvalues. This mode writes no simulations, thresholds or dimension estimates. KMO uses the inverse of S to obtain partial correlations. It is unavailable for indefinite, singular or numerically singular matrices. A trait with a zero denominator has NA adequacy.

## Interpret the output

| File | What to check |
| --- | --- |
| `observed.tsv`, `kmo.tsv` | Ranked eigenvalues, trait-specific adequacy and overall KMO |
| `scree.svg` | The curves and differences for each model. A dashed vertical marker precedes the first rank below threshold. |
| `parallel.tsv` | Observed eigenvalue and type-7 quantile for each rank, their difference and strict above/below flags |
| `draws.tsv` | Simulated eigenvalues by replication and rank. Check stability with more draws and different seeds. |
| `retention.tsv` | Number of leading ranks before the first strict shortfall and the last rank strictly above threshold |
| `source-counts.tsv` | Count following the R code, including its fallback when FA has no crossing |
| `WARNINGS.md`, `analysis-status.json`, `manifest.yaml` | Completion, input hashes, assumptions and runtime diagnostics |

**Check ties and repeated crossings.** The paper describes the last rank above threshold. Both R implementations stop before the first observed value strictly below threshold. Equality alone does not stop that scan. The last exceedance is NA when none exists. Without a shortfall the original PCA count is Inf and the FA code substitutes one. Neither convention establishes a finite estimated dimension. Inspect the plot and rank table before choosing a model.

**Reproducibility.** The Java stream uses R-compatible Mersenne Twister and inversion normals. Symmetric eigenvectors may differ in sign or basis across LAPACK versions. These differences can change a finite simulation even for the same seed. Use `--rscript PATH` with the matching R environment when specific draws matter. Negative sampling eigenvalues below the MASS tolerance cause failure. Smaller negative values within tolerance are truncated only for sampling. PCA retains negative observed eigenvalues.

**SKIP3** means a requested prerequisite is missing. Restore the named input, or supply Rscript and the stated packages through R_LIBS. If installation is prohibited, skip that analysis. No packages are auto-installed. **FAIL2** means an input or computation failed. Check matrix order, symmetry, scale, positive semidefiniteness and any R diagnostics. Retry in a new directory. Inspect `factor-runtime.log` when R emits warnings.

## Evidence and limits

[Comparison results and source fingerprints](genomicsem-parallel/RESULTS.json) include the study code, [supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/), a distinct [four-trait GWAS example](https://github.com/AnnaFurtjes/genomicPCA/tree/87b3d2e3948d0fca43bd98116b7bbf6e43bf3253/data) and the public and cumulative JAR hashes.

The two published FA plots mark three factors. We checked observed PCA, FA and KMO using the 21 correlations printed in Fig. 1a, with a unit diagonal and the already reversed HDL preserved. The manuscript gives overall KMO 0.73. Supplementary Table 5 gives 0.7234359332, which rounds to 0.72. Computing KMO on the rounded correlations gives 0.7226843281. We retained the three values. The original sampling matrix and simulation draws are unavailable, so the study's three-factor decision remains unreplicated.

The comparison runs the original study function and the current package function on the independent example. The two Java builds are tested separately. In the unstandardized example the sixth and seventh sampling eigenvectors have opposite signs in R and Java. Native full-V draws and thresholds differ. The R sampling backend resolves this difference for the tested setup.

Across 21,600 simulated eigenvalues per build, R sampling with Java scoring and the optional MINRES adapter agreed with the original routines to within 2.1 × 10⁻¹⁵. The Java-only comparison covered 12,800 PCA eigenvalues. In the raw full-V case the largest absolute draw difference was 0.005821 or less, and the largest threshold difference was 0.000289 or less. The retained count remained one. The other five Java PCA comparisons agreed to within 2.3 × 10⁻¹⁵. These statements apply to these inputs, seeds and runtimes only. Some CRAN packages were built with R 4.6.2 and loaded under R 4.6.1.

### Reproduce the comparison offline

Use Python 3.11 or later, JDK 21 and a private directory. Obtain the original inputs from the URLs and hashes in the results. Keep the PMC XML as `inputs/P150.xml` and put the remaining four study sources in `inputs/references/` using the filenames in the results. Extract only the referenced scripts from the [Park archive](https://zenodo.org/records/13137680) and [GenomicSEM source](https://github.com/GenomicSEM/GenomicSEM/blob/da95d431a4709693d07eae55e172ade55526948b/R/paLDSC.R). The source comparison requires ggplot2, MASS, matrixStats, gdata, psych, egg, ggpubr and Matrix. It checks package availability before invoking the functions. Use a fresh working directory with room for the simulation tables.

```sh
python tools/literature/ldsc_parallel/studies.py --source inputs --out study.json --matrix rounded.tsv
python tools/literature/ldsc_parallel/verify.py --example risk_taking_stand.RData --park exc.parallel_analysis.R --current paLDSC.R --matrix rounded.tsv --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --work comparison --out check.json
```

The [study checker](../../tools/literature/ldsc_parallel/studies.py) verifies the source hashes and published table cells. The figure readings are manual transcriptions. The [comparison](../../tools/literature/ldsc_parallel/verify.py) checks the study and example inputs, then invokes [the R harness](../../tools/literature/ldsc_parallel/compare.R) on the pinned sources. It also tests missing inputs, missing factor runtime and incorrectly sized V. Inspect the recorded errors in the native runs even when the R-based checks pass.
