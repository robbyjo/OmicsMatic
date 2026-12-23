# Exact binomial tests for enrichment and effect direction

Use `study-stats binomial` to compare a count with a specified probability, test agreement of GWAS effect signs, and adjust related hypotheses together. The command runs offline in Java. It accepts prepared aggregate counts and the original P144 supplement.

**Check the family before using adjusted results.** P144 Supplementary Table 4 reports 26 tissue tests. Applying Benjamini–Hochberg (BH) to those 26 P values differs from the authors' adjusted values for **10 tissues**. Neither set identifies a tissue below 0.05. Keep both columns until the original testing family and adjustment are confirmed. Eight counts remain suppressed.

## Test your own counts

Use a source-built JAR. Save the following tab-separated file as `counts.tsv`. These two rows illustrate separate families, each with one test. Choose the alternative and the reference rate before examining your data.

```tsv
family	id	successes	trials	probability	alternative	tests	rule
direction	concordant	170	217	1/2	greater	1	none
frequency	observed	4	40	0.25	two.sided	1	none
```

```sh
java -jar omicsmatic.jar study-stats binomial --source table --input counts.tsv --out example --no-config --no-log
```

Use UTF-8 TSV with the eight headers in this order. An optional final block of three headers supplies comparisons with published values. Gzip input is supported by the shared table reader.

| Field | How to choose it |
| --- | --- |
| `family`, `id` | Give every row a unique ID within its testing family. Keep identifiers free of padding. |
| `successes`, `trials` | Use integer counts from zero through the number of trials. Trials must be positive. For concordance, align effect alleles first and decide how to handle zero and missing effects. |
| `probability` | Supply a decimal in [0, 1] or a reference count such as `91/2351`. The test treats the supplied probability as fixed. Estimation error from a comparison cohort is outside this model. |
| `alternative` | `greater` includes the observed count in the upper tail. `less` includes it in the lower tail. `two.sided` sums probabilities of outcomes no more likely than the observation, with R's relative tolerance of 1e−7. `strict.greater` returns the exclusive survival probability P(X > x). |
| `tests` | Supply the total hypothesis count for this family, repeated on each row. It must cover all supplied rows. An omitted test contributes as P = 1. Use complete families whenever possible. |
| `rule` | Use `none` for ordinary tests. With `greater` only, `p144` sets P to 1 below twice the expected count. Equality is tested. The gate compares the supplied decimal or fraction exactly. |
| `reported_p`, `reported_q`, `reported_or` | Supply all three columns or omit the block. Use `NA` for individual missing values. The odds ratio compares observed odds to the fixed null odds. A null of zero or one gives undefined reference odds and the output is `NA`. |

To retain a masked `<5` row, supply its positive published P value, `NA` for the reported odds ratio and rule `none`. Its P value participates only in BH. No test or odds ratio is calculated for that row. If a required P value is unavailable, stop the masked-family comparison and seek a complete authorized summary. Never estimate a hidden count from a published probability.

Binomial trials assume independent observations with a common null probability for each test. Check linkage disequilibrium, repeated observations and cohort overlap before testing direction concordance. A binomial direction test does not assess the magnitude of an effect or prove replication.

## Reproduce published comparisons

Run from the repository root. Save [Supplementary Tables 1–5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/41588_2025_2374_MOESM2_ESM.xlsx) as `P144.xlsx` without opening and resaving it. The reader requires SHA-256 `c3796e777fab0808269617a0e32bf4c73d8bdc0477eeb32edf652a662c6a3779`. The last example uses the [additional study counts](../../tools/literature/binomial_enrichment/public-counts.tsv).

```sh
java -jar omicsmatic.jar study-stats binomial --source p144 --input P144.xlsx --out published --no-config --no-log
java -jar omicsmatic.jar study-stats binomial --source table --input published/input.tsv --out replay --no-config --no-log
java -jar omicsmatic.jar study-stats binomial --source table --input tools/literature/binomial_enrichment/public-counts.tsv --out public-counts --no-config --no-log
```

- **[P144](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) position enrichment.** Table 2 has an extra index in its data rows. Columns J, K and M give the successes, trials and null probability. The [authors' R script](https://github.com/reznik-lab/rrna-hotspots/blob/8c5d6d7d572bf1c37e2976f691568b1698ab9015/src/GEL/run_hotspots_snv.R#L95-L115) applies the twice-expected rule before BH. All 138 selected rows pass the gate. An **inferred** denominator of 6,375 reproduces all reported adjusted values. The supplement contains selected results. It cannot establish the complete testing roster or reconstruct upstream probability estimation.
- **P144 tissue comparison.** The 18 disclosed odds ratios imply the same pooled probability of 91/2,351. The paper describes the pooled rate. This fraction is inferred from the table. All 18 two-sided P values and odds ratios agree. For the eight suppressed rows only the reported P and adjusted values are used. The [audit](binomial-enrichment/RESULTS.json) identifies the ten adjusted-value discrepancies.
- **[R011](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597818/)** reports 170 concordant associations among 217. Under an assumed probability of one half, both upper-tail and two-sided calculations satisfy the published P < 1e−15 bound.
- **[P126](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549050/)** reports all eight rare variants were directionally consistent and seven had sufficient power and imputation quality for testing. With eight agreements at probability one half the two-sided P is 0.0078125 and the upper-tail P is 0.00390625. The paper reports 0.007. Confirm the exact convention and denominator before interpreting the difference.
- **[P202](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808983/)** reports one Y-positive result among 181 observations. A two-sided calculation with probability one half satisfies the published P < 2.2e−16 bound.

The alternatives for the last three papers are sensitivity checks. Each is a separate calculation. Their exact settings and software versions were not identified. The [five study-use records](binomial-enrichment/tool-uses.tsv) distinguish named software from tests reported without an implementation. This supplement does not change the 23 December catalog counts.

## Read the warnings first

- **Exit 3 (SKIP3)** means a required input is missing. Restore the file. **Exit 2 (FAIL2)** indicates invalid input or a failed calculation. Check the diagnostic, correct the data and use a new destination. These runs publish no result tables.
- On exit 0 check `analysis-status.json` and `WARNINGS.md`. Review `input.tsv` for the original settings, `families.tsv` for test totals and disagreements, and `results.tsv` for individual estimates and comparisons. `NO_RESULT` means all rows were gated or suppressed. `DIFFERENCE` flags a mismatch beyond relative tolerance 1e−10.
- `UNDERFLOW` means a positive value rounded to zero. Read the natural logs in `log_p` and `log_q`. Mathematical zeros use `-Inf`. Adjustment uses log probabilities. `BOUNDARY` flags a result within eight floating-point steps of log(0.05). It stays out of the passing count pending a higher-precision check. `ROUNDING` flags a gate decision that would differ with ordinary binary multiplication.

## Independent checks

The [verifier](../../tools/literature/binomial_enrichment/verify.py) needs Python 3.10+, Rscript, Java and internet access to read the checksum-pinned public sources. It compares the Java output with [R binom.test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/binom.test.html), pbinom and [p.adjust](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html). The 1,205 generated cases are numerical controls. The verifier also checks the authors' position table, the four articles, TSV replay and failed inputs. Use a fresh directory.

```sh
python tools/literature/binomial_enrichment/verify.py --jar omicsmatic.jar --workbook P144.xlsx --out checks
```
