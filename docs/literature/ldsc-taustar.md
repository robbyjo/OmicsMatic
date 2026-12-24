# Standardized effects in stratified LD score regression

**Read the test definition before interpreting a result.** A standardized coefficient (τ*) is a conditional effect. Enrichment compares the heritability attributed to a category with its share of reference variants. Shared effects can contribute to enrichment even when a conditional effect is small. Keep the two estimates and their P values separate.

Use [partitioned regression](ldsc-stratified-panels.md) for general standardized effects from GWAS summary statistics and LD score panels. Use `ldsc-tools tau-star` for the specific 200-block comparison in [P092, Fig. 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/). Both run in Java. The P092 comparison produces two sets of decisions because the article and its released scripts describe different testing procedures.

## Full-fit effects

With `--overlap-annot true`, each successful trait directory from `partitioned` contains `tau-star.tsv`. The same trait list and panel prefixes as in the [two-trait example](ldsc-stratified-panels.md) work here.

```sh
java -jar omicsmatic.jar ldsc-tools partitioned --traits traits.tsv \
  --ref-ld base,target --w-ld wt --overlap-annot true --frqfile freq \
  --n-blocks 10 --out fitted --no-config --no-log
```

The full-fit estimate follows [Gazal et al., equation 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6133304/) and the [MaxCPP methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6030458/). For coefficient τ, reference count M, annotation standard deviation s and observed-scale total heritability H, the estimate is τ × s × M / H. It expresses the change in per-SNP heritability for a one-SD annotation increase relative to mean per-SNP heritability, conditional on the other columns in that fit.

| Field | Interpretation |
| --- | --- |
| `universe`, `sd` | Unique eligible SNP count and population SD, with divisor M. By default 0.05 < frequency < 0.95. All variants enter with `--not-m-5-50 true`. |
| `coefficient`, `coefficient_se`, `observed_h2` | Joint coefficient, block jackknife SE and observed total, including when the displayed trait total uses liability units. |
| `tau_star`, `se_fixed` | Standardized point estimate and coefficient SE multiplied by the same fixed factor s × M / H. |
| `se_ratio` | Jackknife SE of the ratio. Recompute τ and H for each block deletion, holding reference moments fixed. |
| `rows`, `chromosomes`, `min_per_chromosome`, `sd_within_all` | All annotation rows, chromosome coverage, smallest chromosome size and pooled within-chromosome sample SD before frequency filtering. These fields support the separate P092 calculation. |

A streaming centered calculation uses every eligible reference row, including zeroes and SNPs absent from a particular GWAS. Annotation counts can overlap, so their sum cannot replace M. The full-fit procedure uses the existing joint regression, its weight convention and its retained columns. Check the coefficient and coefficient SE in `coefficients.tsv` for conditional inference. Use [annotation tests](ldsc-annotations.md) for planned coefficient tests and multiple-testing adjustment. Dividing τ* by the ratio SE changes the test.

**Unavailable estimates.** Constant columns have status CONSTANT. NONPOSITIVE_H2 means the total cannot support the standardization. A nonpositive delete total suppresses the ratio SE. Inspect `deletes.tsv`, model rank and reference alignment. Raw estimates remain available. The existing overlap fit requires nonzero annotation sums and nonzero full and delete totals. A centered column with zero sum needs a different regression input specification.

[P104](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) illustrates the continuous-annotation setting with MaxCPP and 75 baseline annotations. The general output provides an additional scale for such models. The exact P104 source results and mapping of its reported effects have not been verified.

## P092 comparison

**Decisions can differ.** Figure 6 describes a one-sided positive test with Benjamini–Hochberg (BH) correction across cell types. The [released calculation](https://github.com/EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis/blob/ec3570ab3f112b29905a7f744d640f1f3434c173/11ldsc/4.1post_process.R#L34-L84) computes two-sided P values. The [summary script](https://github.com/EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis/blob/ec3570ab3f112b29905a7f744d640f1f3434c173/11ldsc/4.2summary.R#L57-L81) selects strictly positive effects, then [applies BH to the pooled positive pairs](https://github.com/EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis/blob/ec3570ab3f112b29905a7f744d640f1f3434c173/11ldsc/4.2summary.R#L218-L226). The comparison uses the same delete-based estimate in both tests to isolate the tail and family choices. The script calculation is for reproduction. Selecting by observed sign before adjustment need not control FDR for the originally planned family.

### Inputs

Fit each target first, jointly with a shared panel of all relevant peaks and the matching baseline annotations. The [authors' command](https://github.com/EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis/blob/ec3570ab3f112b29905a7f744d640f1f3434c173/11ldsc/3heritability_conditioned.sh) uses chromosome prefixes and overlap with printed coefficients and delete estimates. Verify population, genome build, baseline-LD v2.2, reference and conditioning definitions. Do not add a nuisance panel as a tested target.

Create a tab-delimited manifest. Here the same trait has two planned target annotations. For multiple traits use the complete Cartesian product in each family and repeat the total pair count on every row. Use different families for distinct testing plans, such as topics and cell types. Relative paths resolve from the manifest directory. Each model path is unique.

```tsv
family	family_size	trait	annotation	format	path	column	annot_chr	m_chr
cells	2	Y	A	ldsc	fits/A/Y	AL2_0	ref/A.@	ref/all.@
cells	2	Y	B	ldsc	fits/B/Y	BL2_0	ref/B.@	ref/all.@
```

* **ldsc** uses the unextended prefix of `.part_delete`, `.results` and `.log`. The first Category must match `column`. Provide exactly 200 headerless delete rows with one coefficient per category, in result order. Each log must contain one positive observed-scale h² and its SE. Confirm prefix-to-trait correspondence yourself. Check generic L2_0 labels against the actual panel.
* For each autosome 1–22, `annot_chr` expands to a single-target `.annot.gz` or `.annot` with CHR first, SNP and BP in either order, CM fourth and the target fifth. `m_chr` expands to the all-SNP reference `.l2.M_5_50`, one positive count per chromosome. Both prefixes use @. At least two annotation rows per chromosome are required.
* **native** uses the `trait-N` directory of a target-first `partitioned` fit. Put NA in both chromosome prefix columns. Keep `tau-star.tsv`, `deletes.tsv` and `overlap.tsv` together. Use common-variant overlap, all 22 autosomes and 200 blocks. For example, run the following for target A and repeat for B with a distinct output directory.

```sh
java -jar omicsmatic.jar ldsc-tools partitioned --traits traits.tsv \
  --ref-ld-chr A.@,union.@,baselineLD.@ --w-ld-chr weights.@ \
  --overlap-annot true --frqfile-chr freq.@ --n-blocks 200 --out fit-A
java -jar omicsmatic.jar ldsc-tools tau-star --models models.tsv --out compared
```

### What to check

The P092 SD pools within-chromosome residual sums of squares over **all** annotation rows with divisor Σ(n_chr − 1). The reference count is the number of **common** SNPs. Scale each of the first-column delete coefficients by this SD times the common count divided by the fixed observed h². Original files use the printed log value. Native fits use full precision and their computed count. Check the difference if the original log rounded h² substantially.

In `tests.tsv`, `mean` is the mean of the 200 scaled deletes and `se` equals √(199² / 200 × sample variance). The normal statistic is mean / se. The column `p_positive` uses the upper tail and `p_two` uses twice the smaller tail. The `q_figure` adjustment includes every target within each trait. The `q_script` adjustment excludes nonpositive pairs (NA) and pools across all traits of the same family. Both decisions use a strict adjusted P < 0.1. Log columns use natural logs. The three enrichment statistics are carried over from the original first row for comparison. Read `families.tsv` for actual denominators and disagreements.

**SKIP3** means an input is missing. Restore the indicated file and check prefixes. **FAIL2** means an incomplete or inconsistent family, unsupported model, invalid estimate or another input error. Read the diagnostic and `WARNINGS.md`, correct the problem and rerun in a fresh directory. Neither case produces a partial BH family.

## Reproduce the checks

The [validation record](ldsc-taustar/RESULTS.json) distinguishes six synthetic target-first fits from a separate sensitivity example that deliberately replaces the first delete series. The latter checks a decision near 10% and is independent of the original study results. The six original synthetic fits had no decision differences. In the separate sensitivity example, z = 1.95 gave an adjusted P of 0.07676 with the Figure 6 rule and 0.10235 with the scripts. The former alone passed the 0.1 cutoff. No original P092 association or P104 effect was reproduced.

Across 3,912 comparisons, the largest absolute difference was below 5.4 × 10⁻¹⁴. The control checks 3,600 delete coefficients and both standard error definitions. The largest change in h² from log formatting was 3.84 × 10⁻⁹ or less. The comparison uses the corresponding h² for each input format. We also evaluated the numerical expressions from the pinned study scripts on these inputs with local base R file readers. All 79 numerical comparisons agreed within 6 × 10⁻¹⁵. The study’s plotting, cluster submission and underlying biological models were outside that check.

Use the [CBIIT LDSC 3.0.2 checkout](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0) and dependencies from the [panel comparison](ldsc-stratified-panels.md), plus base R. The [Python verifier](../../tools/literature/ldsc_stratified/taustar.py) checks the pinned upstream modules. It reads chromosome-specific LD scores, counts and weights and uses the identical concatenated reference for upstream overlap because the pinned split reader fails on this Python runtime. Java reads the split files directly. The [R control](../../tools/literature/ldsc_stratified/taustar.R) recalculates the two study interpretations. Choose an empty destination path that does not exist.

```sh
python tools/literature/ldsc_stratified/taustar.py --ldsc /path/to/ldsc \
  --java /path/to/java --rscript /path/to/Rscript --jar omicsmatic.jar --out check
```
