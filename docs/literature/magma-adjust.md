# Adjust MAGMA results across declared tests

**Choose the hypotheses before looking at the hits.** Each family groups
the raw tests that share one correction. Include all nonsignificant rows
for Benjamini–Hochberg (BH). An export of hits alone cannot reconstruct BH.
The program checks counts and identifiers. You must verify that the tests
themselves are the intended ones.

```sh
java -jar omicsmatic.jar magma-tools --method adjust --families manifest.tsv --out screened
```

The Java command runs locally on existing MAGMA tables without a MAGMA
installation. See the [upstream workflow](omics-2023-2026/MAGMA_WORKFLOWS.md)
to compute associations. Its `--correct` option controls technical covariates.
The separate [FUMA report](omics-2023-2026/FUMA_MAGMA_REPORT_WORKFLOWS.md)
uses Holm, despite its column name `Pbon`.

## Manifest

Use a UTF-8 TSV with this exact header. Each results path is relative to
the manifest or absolute. This example runs on the committed MAGMA
fixtures if you put the manifest in `src/test/resources/magma`.

```tsv
family	trait	kind	results	p_column	method	alpha	n_tests
genes	A	gene	summary-mean.genes.out.txt	P	bh	0.05	201
sets	A	set	sets.gsa.out.txt	P	bonferroni	0.05	3
properties	A	property	properties.gsa.out.txt	P	fixed	0.025	2
```

- Use distinct family names for separate corrections. Repeat a family name
  to combine tests across traits. Use one distinct file per trait in that
  family and repeat the **total** `n_tests` on each line. The kind, P column,
  method and alpha must agree. For example, two complete tables of 201
  genes each require 402 on both lines for pooled BH.
- Supply whitespace-delimited MAGMA output or a prepared TSV with the
  fields below. Lines starting with `#` are comments. Keep one uniquely
  identified target hypothesis per row. For labels with spaces or repeated
  names, assign stable row IDs and preserve a separate key. Exclude nuisance
  coefficients only according to the study design.
- Supply finite decimal probabilities in [0,1]. Resolve missing tests
  explicitly. The command rejects malformed rows and ambiguous identifiers.

| Kind | Identifier | Required TYPE | Raw probability column |
| --- | --- | --- | --- |
| `gene` | GENE | — | P, P_MULTI, P_SNPWISE_MEAN or P_SNPWISE_TOP1 |
| `set` | VARIABLE | SET | P |
| `property` | VARIABLE | COVAR | P |
| `self` | GENE_SET | — | P |

## What a decision means

`results.tsv` retains raw probabilities and decisions, grouped by family
in first-seen order. `families.tsv` lists supplied, declared, missing and
significant counts. The default comparison is strict `<`. Use
`--comparison le` for `≤` throughout a run, for example for the
[P130 gene threshold](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549054/).
Run different boundary conventions separately. Check values close to a
cutoff against the original precision.

| Method | Value compared with alpha |
| --- | --- |
| `bh` | BH-adjusted P over the complete family, up to 1,000,000 tests |
| `bonferroni` | Raw P times the declared denominator, capped at one |
| `fixed` | Raw P against the literal published threshold. Adjusted P is NA |

An explicit annotated gene count can exceed the number of available
associations. Partial Bonferroni and fixed screens report only the rows
provided, with a warning. A rounded published cutoff can give different
decisions from a newly calculated Bonferroni cutoff.

**Exit 3 means skipped.** Restore the missing manifest or result file.
Leave upstream analyses skipped if their data or runtime are unavailable.
**Exit 2 means failed.** Correct the named file, hypothesis ID, family
size, method or P column. Neither failure publishes screening tables.
Use a new output directory when retrying. Even on success, check
`WARNINGS.md` when present for partial families and reported zero P values.

## Published controls

The [aggregate results](magma-adjust/RESULTS.json) record comparisons
with [R stats::p.adjust](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)
and supplied results. These checks start with published probabilities.
No GWAS, MAGMA association model or conditional regression was refitted.

- [P077](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807864/#Sec27) reports
  per-trait FDR. In [Table 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC12807864.1/41588_2025_2397_MOESM4_ESM.xlsx)
  separate BH within each trait and each of two blocks reproduces all
  130,352 adjusted values within 8 × 10⁻¹⁶. The inferred split uses rows
  2–1329 and 1330–130353. Each trait has 332 tissue/cell tests and 32,256
  other tests. The two blocks share 25 names per trait. Row IDs preserve
  both occurrences. Pooling the blocks within traits changes 389 decisions
  at 0.05. The agreement supports this interpretation of the workbook.
  The authors' exact correction code remains unverified.
- [P072](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/#Sec13) tested
  16,992 terms. The combined analysis in [Table 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786718.1/41588_2023_1584_MOESM4_ESM.xlsx)
  has 43 BH hits. With the printed inputs, 36 adjusted values differ from
  the published ones by more than 5 × 10⁻¹⁰, up to 0.000053242. All threshold
  decisions agree. The authors marked three terms for exclusion after
  conditional analysis, leaving 40. The incomplete European comparison
  column was excluded from the check.
- [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/#Sec25)
  [Tables 25 and 26](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx)
  contain 54 GTEx tissues and 11 BrainSpan stages. BH gives 11 and 3 hits,
  respectively. Bonferroni gives 8 and 3. The published raw cutoffs give
  the same decisions as Bonferroni on these inputs.

## Recheck

Save the three linked workbooks as `P077.xlsx`, `P072.xlsx` and `P150.xlsx`
in a private directory. The [verifier](../../tools/literature/magma-adjust/compare.py)
checks their hashes and runs the [R reference](../../tools/literature/magma-adjust/reference.R).
Use Python 3.10 or newer, base R and the Java package. Use a new report path.

```sh
python -B tools/literature/magma-adjust/compare.py --jar omicsmatic.jar --books workbooks --report comparison.json
```
