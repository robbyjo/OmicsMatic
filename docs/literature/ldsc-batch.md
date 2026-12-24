# Batch genetic correlations with LDSC

For each trait's own SNP heritability and inflation diagnostics, use [h2-batch](ldsc-h2-batch.md). The pairwise command below estimates component heritabilities on the markers shared by each pair.

Use `ldsc-tools rg-batch` to estimate genetic correlations for all pairs of traits or an explicit list. Each comparison intersects two munged GWAS tables with a common reference, aligns the signed statistics and fits two observed-scale heritabilities and a genetic covariance. Java uses the same unpartitioned model as [the prepared two-trait command](../vignettes/ldsc-genetic-correlation.md). No Python installation is needed for analysis.

**Read `analysis-status.json` and `WARNINGS.md` first.** The only admitted correlations are in `correlations.tsv`. The diagnostic tables may contain values from failed fits.

## Study uses

* [P019](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600940/) compared brain-disorder GWAS after matching HapMap3 alleles and using European LD weights. Optional reference alleles provide an additional compatibility check here. Prepare the appropriate variant panel and weights separately.
* [P024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) assessed the 15 pairwise correlations among six disorders. Give the command six traits and select `--pairs all`. Each pair can have different missing SNPs. Use [rg-expression](ldsc-expression.md) for the subsequent comparison with expression similarity. Check the distinction between the mean and median in Figure 5.
* [R039](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) used a zero cross-trait intercept for particular comparisons with independent samples ([supplementary notes](https://pmc-oa-opendata.s3.amazonaws.com/PMC12571882.1/41586_2025_9542_MOESM1_ESM.docx), Note 6). The explicit plan below shows how to set that intercept selectively. Do not assume independence across other comparisons in the same study.

The numerical reference is [CBIIT LDSC](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0). Historical package versions, original participant data and downstream study analyses were not reproduced.

## Prepare tab-separated inputs

Supply plain UTF-8 or gzip files with a `.gz` suffix. Use literal tabs in the examples. Verify ancestry, genome build, identifier mappings, sample overlap, effect directions and summary-statistic quality before fitting.

1. `traits.tsv` lists distinct trait IDs and distinct files. Paths resolve relative to the list. Keep an ID alphanumeric at the start, followed by letters, digits, dots, underscores or hyphens.

```text
trait	file
A	stats/A.sumstats.gz
B	stats/B.sumstats.gz
C	stats/C.sumstats.gz
```

2. Each trait needs columns `SNP A1 A2 Z N` in any order. Use signed Z for the effect of A1 and positive sample sizes, which may vary by variant. The example shows one row only.

```text
SNP	A1	A2	Z	N
rs123	A	G	2.4	51000
```

3. Supply one reference table with the predictor `L2` and regression weight LD score `W_L2` joined by SNP. Order by numeric chromosome (1–22) and base position. If you include reference alleles, supply both `A1` and `A2`. The implementation accepts at most two million reference rows.

```text
CHR	SNP	BP	L2	W_L2	A1	A2
1	rs123	10123	12.1	9.6	A	G
```

**Missing or duplicate records.** A SNP absent from one file is excluded only from comparisons needing that file. Duplicate SNP IDs, missing required fields, invalid numeric data and nonpositive sample sizes invalidate the affected input. This is stricter than the Python reader's first-duplicate and missing-value behavior. Resolve duplicates and missing data explicitly. Additional columns in the reference and trait tables are ignored.

**Allele checks.** Use uppercase A, C, G and T. The command excludes invalid or identical bases, strand-ambiguous A/T or C/G pairs, mismatches between the two traits, and disagreements with supplied reference alleles. It keeps the first trait's direction. Matching the reverse order, with or without a strand complement, negates the second Z. A strand complement alone preserves the sign.

## Choose a model

For all unordered pairs in trait-list order, the default fits all three intercepts in one step. This matches the effective behavior of the pinned Python command when it receives no intercept or two-step options. The example explicitly selects the two-step model. Set `--m` to the variant count appropriate to the LD reference, such as the sum of the relevant chromosome M files. The number below is illustrative. Do not substitute the number of SNPs retained for a pair.

```sh
java -Xmx4g -jar omicsmatic.jar ldsc-tools rg-batch \
  --traits traits.tsv --reference ld.tsv.gz --m 1000000 \
  --pairs all --model two-step --n-blocks 200 --out results
```

| Model for all pairs | Heritability intercepts | Covariance intercept | Estimation |
| --- | --- | --- | --- |
| `two-step` | Both free | Free | Estimate intercepts with a strict chi-square cutoff of 30, then use the full retained rows for slopes |
| `free` (default) | Both free | Free | One step |
| `independent` | Both free | Zero | One step |
| `fixed` | Both one | Zero | One step |

Use fixed settings only with evidence for the assumptions, including absence of correlated errors for zero covariance intercepts. The command does not infer overlap. For explicit comparisons omit `--model` and supply a plan such as the following.

```text
trait1	trait2	h2_intercept1	h2_intercept2	gcov_intercept	two_step
A	B	free	free	0	off
C	A	free	free	free	30
B	C	1.02	free	0.03	off
```

```sh
java -Xmx4g -jar omicsmatic.jar ldsc-tools rg-batch \
  --traits traits.tsv --reference ld.tsv.gz --m 1000000 \
  --pairs pairs.tsv --audit-variants yes --out selected
```

Use `free` or a finite decimal for each intercept. Set `two_step` to `off` for one step or a positive cutoff when all three intercepts are free. Reversed duplicates, self-comparisons and unknown trait IDs are errors. Split lists longer than 100,000 comparisons. The command caches at most two loaded traits. Put comparisons sharing the first trait together to reduce input reads.

* `--chisq-max X` is optional. The [source regression](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/sumstats.py) keeps a row only if `Z1² × Z2² < X²`. This filters the entire fitted population. The two-step cutoff affects the intercept step only.
* `--n-blocks` accepts 2–10,000 and defaults to 200. The effective number cannot exceed the retained SNP count. Small or singular deletion populations may still invalidate a fit.
* `--out-of-range-policy source-summary` suppresses finite correlations with absolute value above 1.2. Use `retain-raw` to retain those estimates with a warning. Neither policy admits nonpositive heritability, zero jackknife standard error or a nonfinite correlation test. Values are never clipped to the interval from −1 to 1.

## Read and audit results

| Exit | Meaning and action |
| --- | --- |
| **0** | All requested pairs succeeded. Review SNP counts and warnings before interpreting them. |
| **3 · SKIP3** | Restore the missing or unreadable input. Check which other pairs succeeded. Rerun in a new directory. |
| **2 · FAIL2** | Correct input, model or numerical issues. When both errors and skips occur, exit 2 takes precedence. Use the pair-level status to identify affected traits. |

A global input failure can leave diagnostics only. An invalid destination cannot be used to save diagnostics. Existing output directories are never overwritten.

* `pairs.tsv` lists requested settings, status and reason, SNP counts, effective blocks and the SHA-256 of each ordered, aligned model input. Each reference SNP contributes to one category. Off-panel counts are separate. In a partial run, use only `OK` rows.
* `correlations.tsv` gives the raw correlation, jackknife SE, Z, two-sided P and natural log P. A finite log P can remain useful when P underflows. No multiple-testing correction is applied.
* `diagnostics.tsv` retains component fits, intercepts, uncertainty, raw test statistics and the bias-corrected ratio. A zero SE can produce a positive infinite source Z and zero P even for a negative correlation. Such tests are diagnostics only.
* `deletes.tsv` gives one row per block of a fitted pair. Boundaries are zero-based half-open offsets into retained rows. Two-step fits can have different boundaries in the two heritability and covariance regressions. As in LDSC, the ratio uses corresponding block numbers.
* Optional `variants-<pair>.tsv.gz` records reference-order decisions and signed Z values. There is no variant audit for a pair with unavailable inputs or a chi-square product overflow. Allow space for a full reference scan per pair. `manifest.yaml` records input and output hashes. Keep files private when inputs are sensitive.

Pair-specific populations can differ. These results do not supply a joint sampling covariance matrix, liability-scale estimates or partitioned LD score regression.

## Reproduce the comparison

The [verification script](ldsc-batch/verify.py) creates six synthetic summary tables with unequal SNP sets, reordered rows and varying sample sizes. Use an unmodified source checkout at the revision linked above and a current Java 17+ JAR. It verifies the upstream file hashes before importing the Python package. The comparison used Python 3.12.16 with NumPy 1.26.4, SciPy 1.14.1, pandas 2.2.3 and bitarray 3.3.1.

```sh
python -I -B docs/literature/ldsc-batch/verify.py \
  --java /path/to/java --jar /path/to/omicsmatic.jar \
  --source /path/to/ldsc --out new-comparison.json
```

* For all 15 pairs, the verifier compares the released `ldsc.py --rg` summary at its printed precision, once with default settings and once with `--two-step 30`. It also compares unrounded component estimates, correlation tests, standard errors, aligned Z values and block deletions. The first pair in the fixture gives 0.3033 by default and 0.2996 with two-step fitting.
* Five additional fits vary the intercepts and cutoff and include incompatible alleles. **The original Python reader raises a KeyError on those raw inputs.** The verifier records each error, uses the original allele filter to exclude invalid combinations on the Python side and reruns the reader on that pair. Java receives the unfiltered files. The verifier checks exclusions and the identities, order and signed values of all retained SNPs. Inspect `original_input_errors` in the JSON. These five fits compare results after the documented reference preprocessing.
* Across 35 fits the checks cover 1,050 delete blocks. The largest absolute difference in the 4,789 numerical checks was below 2 × 10⁻¹³. Separate negative tests cover unavailable or malformed inputs, nonpositive heritability, repeated blocks with zero SE, overflow and output protection. This validates the selected statistical operations on synthetic data.
