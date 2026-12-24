# Multivariate LD score regression in Java

Use `genomicsem-tools ldsc` to estimate a genetic covariance matrix **S** and its joint sampling covariance **V** from munged summary statistics. The command also estimates intercepts and can return genetic correlations. It runs entirely in Java. For original R objects, use the separate [Genomic SEM preparation workflow](../GENOMICSEM_PREPARATION.md).

**Before using results**, confirm that the GWAS and LD files share ancestry, genome build, SNP definitions and allele orientation. Check `WARNINGS.md`, `trait-qc.tsv`, `pairs.tsv` and `blocks.tsv`. Inspect both matrices for rank, conditioning and positive definiteness before downstream fitting. This command neither repairs matrices nor infers the study design.

- **SKIP3** indicates a missing prerequisite. Restore the listed file or keep the analysis skipped if it is unavailable.
- **FAIL2** indicates invalid inputs or a numerical failure. Check duplicate IDs, incompatible alleles, scale factors, block sizes and LD variation. For nonpositive heritability, run with `--stand false` to inspect the unstandardized fit. Retry in a new output directory. Do not interpret results after a nonzero exit.
- **Original R limitation.** A single-SNP jackknife block can cause a dimension error in the pinned R function. Check the smallest `snps` in `blocks.tsv` across every pair. For original comparisons provide enough markers for at least two per block. Java can compute singleton contributions. See the independent check below.

## Running a model

Build with `gradlew.bat executableJar` on Windows or `./gradlew executableJar` on Unix. Use a recent 64-bit Java runtime and size the heap for your panel. A three-trait example manifest follows. Save it as a UTF-8 tab-separated file. The fractions below are illustrative.

```tsv
trait	file	sample_prevalence	population_prevalence
A	munged/a.sumstats.gz	NA	NA
B	munged/b.sumstats.gz	0.40	0.12
C	munged/c.sumstats.gz	NA	NA
```

```sh
java -Xmx4g -jar build/cli/omicsmatic-0.4.1.jar genomicsem-tools ldsc --traits traits.tsv --ld ld --wld weights --blocks 200 --stand true --out joint
java -jar build/cli/omicsmatic-0.4.1.jar genomicsem-tools conditional --first A --second B --covariance joint/S.tsv --sampling joint/V.tsv --out adjusted
```

The second command uses the unstandardized estimates in the [two-predictor analysis](genetic-conditional.md). Read its separate diagnostic requirements. Its trait limit is 24.

- Keep the four manifest headers in the illustrated order. Use 2–64 unique identifiers starting with a letter, followed by letters, numbers or underscores, up to 64 characters. Avoid the reserved labels `SNP` and `Gene`. Relative file paths resolve beside the manifest.
- For quantitative traits enter two `NA` values. For a binary trait supply the sample case fraction P and population prevalence K in (0,1). Match any effective sample size convention to the analysis protocol. Accuracy depends on the supplied prevalence. The command does not estimate it.
- Provide tab-separated plain or gzip summary files with unique columns including `SNP`, `A1`, `A2`, `Z` and `N`. Use signed Z for A1 and a positive, possibly fractional per-SNP sample size. Incomplete rows with an empty or `NA` field in **any** column are excluded before matching. Remove unused columns if that exclusion is unintended. Matched SNP IDs must be unique. Use uppercase, forward-strand SNP alleles. The native reader requires an exact pair or a swap, rejects incompatible pairs and flags palindromic markers. The original function relies on A1 alone. Perform strand alignment and any MHC, INFO, MAF or ancestry exclusions before analysis.
- In `--ld`, provide one tab-separated `1.l2.ldscore.gz` with CHR, SNP, BP and L2 and a single positive integer in `1.l2.M_5_50` per chromosome, replacing 1 with the chromosome number. CM and MAF columns are optional. Omit `--wld` to use the same scores for weighting. Otherwise supply corresponding score shards in the weight directory. Confirm identical SNP positions. Only SNPs present in both LD panels enter the fit.
- `--chr` is the maximum chromosome, default 22. `--select` accepts ALL, ODD, EVEN or a distinct comma-separated list such as `1,3,9`. The reference count M sums the selected M files. Sort order is chromosome, BP and then LD input order for ties. Verify any tied positions near block boundaries.
- By default each trait excludes Z² above the larger of 80 and 0.001 times its maximum matched N. A positive `--chisq-max` sets one cutoff. Threshold ties remain. The covariance calculations use the post-filter markers.

## What the matrices mean

The implementation follows [Genomic SEM ldsc.R at da95d43](https://github.com/GenomicSEM/GenomicSEM/blob/da95d431a4709693d07eae55e172ade55526948b/R/ldsc.R). This is a single-annotation analysis. Multivariate GWAS, stratified enrichment and structural model estimation are separate steps.

1. The default `--intersection pairwise` fits each diagonal on its trait's retained markers and each off-diagonal on the intersection of those two traits. For identical SNPs in every model, use `--intersection common`. This additional option restricts all traits **after** their individual filters. It can change S, the weights and V.
2. In each fit, estimate the initial heritability weight per trait from M times the excess mean chi-square divided by the mean of L2 × N, bounding only the initial weight estimate to [0,1]. The overcounting and heteroskedasticity corrections floor scores at one for weighting. Regress Z² or the aligned signed Z product on the original L2 with a free intercept. Pair weights square the sum of the two initial square-root weights. Scale the slope by M divided by the geometric mean of the two mean sample sizes.
3. Keep the full-fit weights and mean sample sizes fixed in each deletion. Partition n sorted variants at the floors of B+1 evenly spaced positions from 1 to n, including n in the final block. Match deletions by block **ordinal**. With different marker sets, a block number can span different SNPs in different regressions. Compute V from centered delete estimates with multiplier (B−1)/B.
4. B defaults to 200. Above 18 traits the original formula replaces B with (p+1)(p+2)/2 + 1 for p traits. At most B−1 dimensions of V can have nonzero variance. The option accepts 2–10,000 blocks and each fit needs more than B SNPs and a nonsingular design after every deletion.
5. For binary traits, use K²(1−K)² / [P(1−P) φ(t)²], where φ is the standard normal density and t is the upper-tail threshold for K. Each pair uses the geometric mean of its two trait multipliers. Scale both axes of V. With `--stand true`, additionally scale by the fitted genetic standard deviations. These are fixed-denominator standard errors. Do not interpret them as a delta-method calculation.

| Output | Interpretation |
| --- | --- |
| `S.tsv`, `I.tsv` | Trait-labelled genetic covariance and intercept matrices. |
| `V.tsv` | Joint sampling covariance in A:A, A:B, A:C, B:B, B:C, C:C order for three traits. The leading header is `id`. |
| `S_Stand.tsv`, `V_Stand.tsv` | Genetic correlations and sampling covariance on that scale, only when requested. |
| `pairs.tsv` | Counts, orientation reversals, effective regression N, M, mean products, intercepts, estimates and standard errors. `observed` precedes liability conversion. |
| `trait-qc.tsv` | Missing, unmatched and high-chi-square counts, retained SNPs, palindromes and liability multipliers before the optional common intersection. |
| `blocks.tsv` | Each block's first and last SNP, count, observed-scale delete estimate and delete intercept. |
| `manifest.yaml`, `analysis-status.json`, `WARNINGS.md` | Input and output hashes, parameters, status and actions to take. |

## Evidence and limits

[Machine-readable results](multivariate-ldsc/RESULTS.json) distinguish synthetic fits, the independent QR check and reported study data.

- [P035](https://pmc.ncbi.nlm.nih.gov/articles/PMC12779569/) used multivariable LDSC for 14 psychiatric traits. The study applied liability conversion to case-control traits while keeping nicotine dependence continuous. Supplementary Table 1 gives 90 numerically checkable correlations consistent with the rounding of S. One ASD–AUD covariance is bounded and remains unresolved.
- [P131](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553304/) used LDSC after MHC exclusion. For Supplementary Table 1's Z > 7 branch, 19 of 29 traits passed and 16 passed the subsequent covariance screen. **PSC, PSV and T1D** have absolute differences above one between the reported Z and displayed heritability divided by SE. Preserve the reported Z. The checked decisions were unchanged. The [authors' script](https://github.com/damian-wo/MDD-pleio/blob/a288c76fa24fb17bedbdf4ff148d735bc5e2a9c8/LDSC/LDSC.all.traits.R) enumerates files at runtime. We applied the 17 positional prevalence settings to synthetic traits without inferring the original file order.
- [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) used correlation and sampling covariance for parallel analysis of seven metabolic traits. Supplementary Table 4 supports seven ratio and SE checks and six sign-only checks, with fasting glucose repeated across panels. These diagnostics cannot recover V.

Reproducing the study fits requires the authors' original munged data, reference files, exact exclusions and settings. The public summaries alone cannot establish off-diagonal sampling covariances.

### Repeat the software comparisons

Use Python 3.11 or later and a local R installation with readr, stringr, gdata and gtools. Supply a directory containing the unmodified `ldsc.R` and `utils.R` from the linked commit. The checker verifies their [source pins](../../tools/literature/genomicsem/PROFILE.json). Add repeated `--library DIR` flags for private R library paths if needed. If installation is unavailable, skip these external comparisons. The native command remains usable.

```sh
python -B tools/literature/multivariate_ldsc/verify.py --java /path/to/java --jar build/cli/omicsmatic-0.4.1.jar --rscript /path/to/Rscript --source /path/to/GenomicSEM/R --out comparison
Rscript --vanilla tools/literature/multivariate_ldsc/singleton.R /path/to/java build/cli/omicsmatic-0.4.1.jar comparison
python -B tools/literature/multivariate_ldsc/studies.py --out study-checks.json
```

The first check compares 62,592 numeric fields across eight setups against the original R function. It exercises chromosome selection, separate weights, reversals, different SNP sets, fixed and automatic cutoffs, mixed liability conversion and the 19-trait block override. For common-mode verification the original function receives independently restricted tables. The generated S and V also feed the conditional command.

**Comparison environment.** The historical complete R installation could not be restored from the current archives. We sourced the two unchanged R files directly on R 4.6.1 with readr 2.2.0, stringr 1.6.0, gdata 3.0.1 and gtools 3.9.5. The last two CRAN packages were built under R 4.6.2 and have separate checksums. The previous package profile remains unchanged.

**Independent result.** On 403 SNPs and 19 traits, 20 of 211 blocks contained a single SNP. The original R function failed with non-conformable arguments. The second command uses base R weighted QR on each retained set. It checks all 40,090 deletions and 36,100 V entries independently. The successful original 19-trait comparison used 1,061 markers.

The third command checks the published supplementary tables, downloading the three pinned files in memory. Use `--inputs DIR` with their original filenames to work offline.
