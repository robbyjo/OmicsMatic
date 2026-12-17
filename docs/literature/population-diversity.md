# Population diversity and pairwise differentiation

[P109, Liu and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631756/) report nucleotide diversity (π) and population FST around candidate regions in grapevine. The Population genetic analyses section credits VCFtools 0.1.13 and genomics_general jointly. The article leaves their individual roles, the genomics_general revision, filtering and the exact windows unspecified. This native Java workflow implements the pairwise distance statistics of [groupDistStats](https://github.com/simonhmartin/genomics_general/blob/39243440565d138f3eedd1f99b62916254706f71/genomics.py#L956-L995), used by [popgenWindows.py](https://github.com/simonhmartin/genomics_general/blob/39243440565d138f3eedd1f99b62916254706f71/popgenWindows.py#L48-L53). Its revision is a validation reference chosen after publication. It does not reproduce Fig. 3g or estimate Weir–Cockerham FST.

## Run on numeric tables

```sh
java -jar omicsmatic.jar population-diversity windows --input calls.tsv --out results
java -jar omicsmatic.jar population-diversity counts --input complete.tsv --out results-counts
```

Supply a fresh output path and a tab-separated table. Give each site one row per window. Keep window rows together, using unique site IDs within each window. Include invariant sites if your target denominator includes them. With a variant-only input the result describes only the supplied variants.

In `windows` mode, each column after `site` identifies one copy by `population:copy`. Keep copy identities fixed. Use numerical allele categories 0 through 3, or a period for missing data. The categories must be consistent across populations at a site. A diploid dosage is unsuitable here. Do not treat a dosage column as a single copy.

```
window	site	X:a	X:b	Y:a	Y:b
w1	1	0	1	1	1
w1	2	0	0	0	0
w2	3	.	1	0	2
```

In `counts` mode each population has one column containing four nonnegative integer counts ordered by category 0 through 3. Use only complete, fixed membership within each window. Counts may differ between windows. Equal totals cannot prove identical membership. If observations are missing, use `windows` with copy-level data. The first window above can also be summarized as follows.

```
window	site	X	Y
w1	1	1,1,0,0	0,2,0,0
w1	2	2,0,0,0	2,0,0,0
```

The implementation allows 256 populations and 4,096 columns after the two identifiers. Aggregate counts support up to 1,000,000 copies per population. Copy mode uses quadratic time per site and quadratic memory in the number of copies.

## Interpret the output

- `populations.tsv` reports π per window and population. A copy pair's distance is its fraction of unequal categories among jointly observed sites. `--min-sites 1` requires at least one such site by default. Average usable distances with equal weight per pair. In complete tables this equals the mean across sites of unequal unordered pairs divided by all unordered pairs.
- `pairs.tsv` gives cross-population mean distance (`dxy`), pooled diversity (`pi_total`), copy-count-weighted mean within-population diversity (`pi_within`), and `fst = 1 - pi_within / pi_total`. Negative values are retained. Pooled diversity includes all usable within and between pairs before applying the pooled coverage threshold. Each group contributes its full copy count to the weights.
- `pairs` and `pooled_pairs` count distinct usable pairs. The upstream coverage calculation includes the masked self-comparisons in the denominator. For a within or pooled matrix with n copies it is twice the usable pair count divided by n². Between populations divide the usable count by the product of group sizes. `--min-data 0.01` applies to each matrix independently. With two complete copies within a group, coverage is 0.5.
- Undefined results are `NA`, including missing comparisons, insufficient coverage and zero pooled diversity for FST. A supplied window below the site minimum remains visible. Full-precision outputs can differ from rounded upstream text.

**Check WARNINGS.md and analysis-status.json.** Inspect missing calls and coverage before interpreting results. For exit 3 (`SKIP3`), restore the missing input. For exit 2 (`FAIL2`), correct the indicated format, repeated identifier, noncontiguous window, count or threshold and retry with a fresh destination. Failed analyses publish no result tables.

## Independent checks

The optional verifier needs Python and NumPy (tested with NumPy 2.4.4). Save the following exact references together. The verifier checks their SHA-256 digests before loading the original Python module locally. The upstream repository has no declared license at this revision. No upstream code is bundled. Use an authorized local copy for verification.

- [p109.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631756.1/PMC11631756.1.xml)
- [genomics.py](https://raw.githubusercontent.com/simonhmartin/genomics_general/39243440565d138f3eedd1f99b62916254706f71/genomics.py)
- [popgenWindows.py](https://raw.githubusercontent.com/simonhmartin/genomics_general/39243440565d138f3eedd1f99b62916254706f71/popgenWindows.py)

```sh
python -I -B -X utf8 docs/literature/population-diversity/verify.py --source /path/to/references \
  --java /path/to/java --jar /path/to/omicsmatic.jar --out new-report.json
```

The verifier calls the original `Alignment.groupDistStats` on synthetic numeric arrays with three unequal populations, invariant sites, fixed differences, missing observations and several coverage thresholds. It also tests the complete-count calculation. The only study-data check uses the two genotype categories reported in Fig. 3h. For BeWi the two counts 272 and 51 imply category totals 595 and 51. For SSC the counts 288 and 58 imply totals 634 and 58. Applying the original `baseCountPi` to those categories gives single-site values about 0.145655 and 0.153802. These are worked examples restricted to the reported categories. They cannot recover population-specific estimates or the study's original window statistics.
