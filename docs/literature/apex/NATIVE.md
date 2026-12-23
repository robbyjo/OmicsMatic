# APEX fixed-effect cis-eQTL meta-analysis

[Add pooled METAL frequencies to APEX signals](FREQUENCIES.md) for P212. Choose gene-specific or shared markers and check the reported allele before using a frequency.

`apex-qtl marginal` combines independent cohorts for each gene and variant. `apex-qtl stepwise` identifies conditionally distinct leads using study-specific covariate-adjusted genotype cross-products. P212 used APEX for skeletal muscle cis-eQTLs in GTEx and FUSION, then used the separately named Apex2R package to isolate each signal in genes with multiple leads. The article reports fixed effects and a selection threshold of 10⁻⁵. Its exact executable version and full command line were unspecified. [P212 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) · [APEX meta-analysis guide](https://corbinq.github.io/apex/doc/mode_meta/) · [Study-cited source](https://github.com/lin-lab/apex/tree/c8ff6b38b202919c34df41bc94809e96fee857ff)

```sh
java -jar omicsmatic.jar apex-qtl marginal --scores scores.tsv.gz --weight ivw1 --out marginal
java -jar omicsmatic.jar apex-qtl stepwise --scores scores.tsv.gz --covariance covariance.tsv.gz \
  --pvalue 1e-5 --rsq 0.7 --backward --out conditional
```

## Import original binary stores

Run the hash-pinned original Apex2R reader with a study/prefix TSV and a one-column gene list headed `gene`. Each prefix is resolved relative to the study manifest. The source directory contains the original R and C++ reader files. Use a separate new output directory for each step.

```sh
java -jar omicsmatic.jar apex-qtl import-original --studies studies.tsv --genes genes.tsv \
  --build GRCh38 --source-dir /path/to/apex/src/R --out decoded
java -jar omicsmatic.jar apex-qtl stepwise --scores decoded/scores.tsv \
  --covariance decoded/covariance.tsv --pvalue 1e-5 --rsq 0.7 --out native-from-stores
```

The reader exports the expression scale and signed covariance actually stored in each cohort. An independent Java pass verifies allele keys, block membership and all expected off-diagonal pair counts against `import-summary.tsv`. An absent cohort store or missing R toolchain yields SKIP3. Missing original covariance fails the conversion with the affected input identified. The build declaration comes from the caller and must match the actual coordinates. [Original reader setup](APEX2R.md)

## Sufficient statistics

Use independent cohorts and a single complete sample set for each study/gene. Use the same genome build and forward strand across cohorts. Both TSVs accept gzip and must be grouped by gene in ascending lexical order. Each gene can have one or more participating cohorts. Within a gene, the native analysis uses variants whose allele-specific keys occur in all participating cohorts. It reports the union and intersection sizes and warns about excluded records. Include only the intended cis interval. For comparison with an upstream analysis, use the same genotyped variant universe in each cohort.

| Score column | Meaning |
| --- | --- |
| `gene`, `study`, `build` | Trait, independent cohort and genome-build identifiers. |
| `variant` | CHROM:POS:REF:ALT, with uppercase DNA alleles. Dosage counts copies of ALT. |
| `n`, `null_df` | Number of people and residual degrees of freedom after fitting the cohort’s full null design, including its intercept. |
| `null_rss` | Sum of squared covariate-residualized expression values. |
| `score` | Cross-product of covariate-residualized ALT dosage and expression. |
| `variance` | Sum of squared covariate-residualized ALT dosages. |

The covariance table uses `gene study variant1 variant2 covariance` as tab-separated columns. Supply one off-diagonal entry for each pair of shared variants in each cohort, including exact zeros. The value is the sum of products of the two residualized dosages. Keys must match the corresponding local score rows. REF/ALT swaps reverse a score and each cross-product involving exactly one reversed variant. Effects use the ALT from the first supplied orientation of each variant. The importer requires an explicit common build for each gene. It preserves split multiallelic identities and performs no strand guessing, liftover or imputation.

For example, in R, let `X` be a full-rank design including an intercept, `G` the ALT dosages and `y` the quantitative trait in the intended units, all with the same row order and complete mask. Then form the inputs as follows.

```r
q <- qr(X)
g <- qr.resid(q, G)
r <- as.numeric(qr.resid(q, y))
n <- length(r)
null_df <- n - q$rank
null_rss <- sum(r^2)
score <- as.vector(crossprod(g, r))
genotype_crossproducts <- crossprod(g)
variance <- diag(genotype_crossproducts)
```

Raw expression and within-cohort standardized expression produce different effects. Apply the chosen transformation before residualization and calculate both scores and RSS on that same scale. In the historical 2021 executable, raw individual-level OLS matched the cohort cis tables, but the saved null residual SD was divided by the original within-cohort expression SD. The resulting meta-analysis used standardized-trait units. To compare that output with native Java, standardize expression within each cohort before calculating the inputs. The published P212 meta-analysis summaries are outputs. They omit the complete cohort-specific adjusted genotype cross-products needed to refit its conditional search. [Public study summary descriptions](https://datasetcatalog.nlm.nih.gov/dataset?q=0002017891)

## Models and output

Write U = G′Py, V = G′PG and R = y′Py, where P projects out the cohort covariates. For IVW-0, each cohort receives weight d/R with d equal to its null residual degrees of freedom. For IVW-1, the weight for one variant is (d−1)/(R−U²/V). Both calculate beta as the weighted sum of U divided by the weighted sum of V. IVW-1 uses the inverse square root of that weighted V for its standard error. IVW-0 uses the pooled alternative residual variance, dividing by total null df minus one. The two-sided P-value uses the F upper tail with 1 and total null df minus one degrees of freedom. `marginal` defaults to IVW-1. Each row includes beta, SE, P, natural log P, contributing sample count and residual df.

Stepwise fitting uses IVW-0 for all variants. It projects the pooled score vector and covariance onto the complement of the selected variants and subtracts the corresponding fitted sum of squares. The conditional SE uses the remaining RSS and df after fitting the candidate. Candidates must retain more than 1−`--rsq` of their original genotype variance. The strongest finite candidate enters first, even when weak. Each subsequent candidate must pass the strict raw P threshold. Ties follow genomic position, then the first supplied order at each position. Equivalent proxies can change the selected variant identifier. In the eight-gene benchmark, the 2021 binary and the 2023 source selected different first variants at SPIRE1 with matching estimates. With `--backward`, the weakest older lead can be dropped when its joint P exceeds the same threshold. Default limits are ten selected signals and 100 iterations. The program records a warning if a limit is reached. Set the same explicit R² and P cutoffs when comparing implementations.

- `marginal.tsv` includes the full declared intersection. The original program emitted 789 of 797 pairs in an eight-gene comparison and omitted the final cis variant in each gene. The native table retains all 797 supplied pairs. The comparison used two nonoverlapping partitions of public GEUVADIS lymphoblastoid genotypes and measured expression for eight genes chosen from P212.
- `signals.tsv` identifies each retained lead with its marginal, entry and final joint coefficients, standard errors and P-values. `entry_passes_threshold` and `joint_passes_threshold` answer different questions. Joint P-values may exceed the entry threshold. All selected rows are preserved.
- `selection.tsv` records additions and removals. `gene-summary.tsv` includes sample/variant coverage and stopping reason. The output directory records input hashes and analysis status.

**Missing inputs return SKIP3.** Restore the indicated tables or increase the Java heap for a dense covariance block. **Invalid statistics return FAIL2.** Check units, sample masks, genomic build, allele order, degrees of freedom and covariance completeness. For user-supplied cross-products, the native stepwise command requires positive semidefiniteness and a rank compatible with the declared residual degrees of freedom. Supply unrounded signed cross-products.

The original APEX compressed store can encode a correlation slightly outside [−1, 1] or a covariance matrix with negative eigenvalues. In two measured GEUVADIS partitions, the largest absolute correlations for the SPIRE1/MPPE1 interval were 1.00112 and 1.00131. Keep the generated `apex-import.json` alongside both exported tables, or pass its path through `--import-receipt FILE` if the files are moved. The CLI checks the source and reader version, table hashes and build. It reports affected gene/study blocks in `covariance-qc.tsv` and individual correlation discrepancies in `covariance-discrepancies.tsv`. Stepwise fits use the original decoded cross-products and require positive remaining genotype variance, model RSS and residual degrees of freedom. Undefined per-variant results and weak first leads are flagged without dropping other valid estimates. Each command requires a new output directory.

The native operations cover homogeneous fixed effects for unrelated cohorts with complete scores. Use the original operation adapters for the supported cis, store and fixed-effect meta-analysis modes on source-format files. Other upstream model options require the appropriate APEX program. The source program’s `--use-marginal-pval` corresponds to the Java raw-P selection option; APEX also supports ACAT-based selection. [Original command guide](ORIGINAL.md) · [Package verification](BUILD.json)
