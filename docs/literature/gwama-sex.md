# Sex-stratified GWAS meta-analysis in Java

[Pool cohort summaries with GWAMA in Java](gwama-native.md) using `gwama-native`. Choose fixed effects, DerSimonian–Laird random effects, both models or the P074 filters and lead sensitivity analysis. Inspect marker decisions and cohort weights before using results.

Use `gwama-sex` for inverse-variance fixed effects from independent cohort summaries. The native command reports the two single-sex tests, the combined test, the GWAMA two-degree-of-freedom association test and the contrast between sexes. It needs no external executable. The [original workflow](GWAMA_WORKFLOW_DEVELOPMENT.md) remains available for historical behavior, including file parsing, filters and genomic control.

**Check independence and allele orientation first.** Prepare nonoverlapping estimates for the same trait, effect units, genome build and strand. Do not include a combined estimate among its contributing rows. This command cannot detect shared participants. It makes no strand, sample overlap or genomic control correction. A screen identifies rows for further review. It cannot establish independent or novel associations.

## Try a small example

Save these illustrative estimates as tab-separated `effects.tsv`. The second contribution is relative to G and is reversed before pooling. The last marker lacks a female estimate.

```tsv
trait	marker	cohort	sex	ea	nea	beta	se
hip	rs1	west	M	A	G	0.08	0.04
hip	rs1	east	M	G	A	-0.08	0.04
hip	rs1	west	F	A	G	0.40	0.04
hip	rs1	east	F	A	G	0.40	0.04
hip	rs2	west	M	C	T	-0.1	0.03
```

Save these illustrative published scores as `scores.tsv`. Use signed Z values aligned to one effect allele. The nominal cutoff in the last example is an explicit assumption.

```tsv
trait	marker	ea	nea	z	male_z	female_z
hip	rs3	A	C	4.242640687119285	-2	8
```

Replace `omicsmatic.jar` with the executable JAR. Each output directory must be new.

```sh
java -jar omicsmatic.jar gwama-sex --input effects.tsv --scale beta --out pooled
java -jar omicsmatic.jar gwama-sex --input scores.tsv --scale z --profile r035 --out unresolved
java -jar omicsmatic.jar gwama-sex --input scores.tsv --scale z --profile r035 --nominal-p 0.05 --out sensitivity
```

For rs1 the combined beta is 0.24 with SE 0.02. For rs2 the male fit remains available and the cross-sex results are `NA`. For rs3 the last two calls give `REVIEW_NOMINAL` and `PASS`, respectively.

## Prepare summary tables

Group rows by the exact pair `trait` and `marker`. The same marker can recur in different phenotypes. Use unique cohort and sex pairs within a group. Input may be plain or gzip-compressed TSV. Headers must be unique. All modes require `trait marker ea nea`.

| Scale | Additional columns | Interpretation |
| --- | --- | --- |
| `beta` | `cohort sex beta se` | Signed coefficient and positive SE on one common scale. |
| `or` | `cohort sex or lower95` | Odds ratio and lower 95% confidence limit. Beta is ln(OR). SE is (ln(OR) − ln(lower95)) / 1.96. Do not pass an OR-scale SE. |
| `z` | `z male_z female_z` | One row of three signed summary scores per group for checking published results. No effects, SEs, contributor counts or independent Q are inferred. |

Use M and F as recorded in the source GWAS. The first row specifies the output alleles. Exact swaps negate beta. Reverse complements and mismatched pairs require resolution upstream. If a published biallelic table provides only the effect allele, supply `nea=.` with `--effect-only true`. This requires identical effect alleles across rows. Verify variant identity separately.

To inflate **unadjusted** SEs with the P074 rule, add `ldsc_intercept` and pass `--ldsc true`. Each intercept above 1 multiplies its SE by the square root of the intercept. Do not inflate already corrected estimates. This option applies only to effect input.

## Interpret the tests

* `results.tsv` contains one row per trait and marker, with study counts, beta, SE, Z and P for the pooled, male and female fits. Counts refer to contributing estimates. `contributions.tsv` records each input, swap, aligned coefficient and adjusted SE for effect input.
* `p_diff` uses the sum of squared male and female Z values with two degrees of freedom. It tests association allowing different effects. It can be small even for equal effects.
* `p_het` applies GWAMA 2.2.2's one-degree-of-freedom polynomial tail to the absolute difference between that sum and squared combined Z. The same legacy approximation supplies the single-sex and combined association P values. Very small tails may underflow to zero. A negative difference can indicate rounding or inconsistent Z values.
* `q_between` uses the squared difference of the two pooled betas divided by the sum of their variances. `p_between` is the direct upper chi-square tail with one degree of freedom. This avoids subtraction of large, nearly equal statistics. The two heterogeneity P values can straddle a cutoff.

**Read `WARNINGS.md` and `analysis-status.json`.** A group missing one sex is `INCOMPLETE`. Supply the missing estimate to test that group. With no profile, complete groups have screen `NONE`. Exit 3 (SKIP3) means restore the missing input or skip the analysis. Exit 2 (FAIL2) means correct the data or options and retry in a fresh directory. No partial results are published after an invalid group.

## Compare with the two papers

### R035 · Osteoarthritis

The [Nature study](https://www.nature.com/articles/s41586-025-08771-z) required a single-sex P ≤ 1.3 × 10⁻⁸ in at least one sex, a differentiated P ≤ 1.3 × 10⁻⁸ and a heterogeneity P ≤ 0.0125. `--profile r035` checks all three. When the signs differ, the authors also required nominal significance in the other sex. The paragraph gives no numerical nominal threshold. Without `--nominal-p`, otherwise passing opposite-sign rows require review. When supplied, the larger single-sex P must be strictly below that value.

[Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12119359.1/41586_2025_8771_MOESM3_ESM.xlsx) contains 77 rows for 65 marker strings and eight phenotypes. We checked published P values against both the signed scores and a refit using sex-specific ORs and lower limits. With a nominal cutoff of 0.05 all three screens agreed on 44 passing rows, including the four labelled new by the authors. Of 770 P comparisons, only the refit for AK34 differed by more than 0.5% relative error (0.506%). The comparison retains the discrepancy. Use the conditional and validation analyses to assess independence and novelty separately.

### P074 · Aortic stenosis

For the [Nature Genetics study](https://www.nature.com/articles/s41588-025-02417-6), `--profile p074` uses `p_between < 0.01` on the five preselected independent sex-specific leads. The user supplies the lead set. Confirm the genomic distance and LD exclusions separately. The test for combined-sample leads has a different population and correction.

[Tables 3, 6 and 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/41588_2025_2417_MOESM4_ESM.xlsx) supply paired estimates for only rs17805623 among those five. The OR-based calculation gives 4.29 × 10⁻⁸ versus 4.86 × 10⁻⁶ reported. Both pass the cutoff. The difference remains unresolved with rounded inputs. Table 6 has 133 male and 45 female rows versus 123 and 43 leads in the text. Obtain the unrounded estimates, remaining pairs and inclusion records before claiming replication.

## Reproduce the checks

Use Python 3.11+ from the repository root. The [synthetic check](../../tools/literature/gwama_sex/verify.py) requires the privately installed Windows GWAMA 2.2.2 executable identified by the [runtime record](gwama-workflow-validation/LOCAL-RUNTIME.json). It compares 144 marker fits over 504 contributions with and without allele swaps, including missing strata and tail underflow. The [study comparison](../../tools/literature/gwama_sex/study.py) runs independently with only the Java package and four public files. Save each URL under the filename in its SOURCES table. It verifies sizes and SHA-256 before analysis.

```sh
python -B tools/literature/gwama_sex/verify.py --java JAVA --jar JAR --gwama GWAMA_EXE --work synthetic
python -B tools/literature/gwama_sex/study.py --java JAVA --jar JAR --refs refs --work studies
```

Inspect `comparison.json`, `study.json`, `R035-comparison.tsv` and `P074-comparison.tsv`. Four missing pairs are explicitly marked `SKIP_MISSING_PAIR`.
