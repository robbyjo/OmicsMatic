# Compare MAGMA cell-type associations across correction families

**Read `WARNINGS.md` and `analysis-status.json` before interpreting the tables.** This Java command takes existing test results and compares two ways to adjust the raw probabilities. It does not run MAGMA, recreate a missing expression reference or establish which correction family a paper used.

## Run the P035 comparison offline

From the repository root, use the current executable JAR and the retained study tables. No MAGMA installation, R library or cloud account is required for this comparison.

```sh
cd docs/literature/magma-celltyping
java -jar ../../../build/cli/omicsmatic-0.4.1.jar magma-celltyping compare-associations --profile p035 --tests STUDY-ASSOCIATIONS.tsv --magma STUDY-MAGMA.tsv --ewce STUDY-EWCE.tsv --published STUDY-PUBLISHED.tsv --out comparison
```

[P035](https://www.nature.com/articles/s41586-025-09820-3) reports averaging the separately adjusted MAGMA and EWCE values. [Supplementary Tables 48 and 49](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx) give the individual results and the reported average. The profile uses the 30 adult **Siletti et al.** comparisons for **NonNeuronal** cells in Table 49. The [existing reanalysis](PAPERS.md) has 180 raw values for six factors, ten cell types and three models. The study's original cell-type datasets and exact correction families are unavailable.

For each model, [Benjamini–Hochberg adjustment](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html) is calculated twice, using all 60 raw tests and then just the 30 tests for F2 (SB), F4 (Int) and P (P-factor). F1, F3 and F5 contribute only to the larger family. The command compares both sets of adjusted values on the same 30 focal rows. It checks the three historical control columns in the archived input independently and refuses a mismatch. It uses each model's own raw values. Converting a one-sided probability into a two-sided probability could change values because of rounding.

### What changed at the 0.05 cutoff

Both family sizes gave the same decisions for these 30 comparisons. A different model choice changed several decisions.

| Model | Metric | Both below | Published only | Reanalysis only | Neither |
| --- | --- | ---: | ---: | ---: | ---: |
| Positive linear | MAGMA | 8 | 6 | 6 | 10 |
| Two-sided linear | MAGMA | 8 | 6 | 7 | 9 |
| Top-decile marker sets | MAGMA | 3 | 11 | 0 | 16 |
| Positive linear | Average | 2 | 0 | 0 | 28 |
| Two-sided linear | Average | 2 | 0 | 0 | 28 |
| Top-decile marker sets | Average | 1 | 1 | 0 | 28 |

**Check direction.** The additional two-sided F2 fibroblast result has a negative coefficient (−0.0024795). Calling this positive enrichment would reverse its meaning. The comparison of averages holds the printed EWCE result fixed and replaces just the MAGMA component. It compares that arithmetic mean to the authors’ independently rounded average. The mean has no new FDR guarantee. See [the study comparison](STUDY-ASSOCIATIONS.json) for MAGMA-only controls and [the table audit](STUDY-TABLES.json) for rounding differences.

## Compare your own results

Use UTF-8, tab-separated files with the indicated headers. Pick one stage, dataset and region. Supply the intended population of tests before selecting significant results. The command cannot recover a model or cell type missing from every source.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar magma-celltyping compare-associations --tests raw.tsv --design factors.tsv --stage adult --dataset Study --region Cortex --magma reported.tsv --alpha 0.05 --out comparison
```

* `--design` has columns `factor` and `published_factor`. Enter each factor once. Give each focal factor its unique published name. Use the literal `NA` for each factor that belongs only to the larger family. At least one factor must be focal. Use the three stratum flags with this design. The fixed `--profile p035` supplies its own mapping, stratum, cell types, models and directions.
* `--tests` has the five columns `factor mode cell_type test_direction p` in that order, separated by tabs. For full statistics use `factor mode cell_type test_direction tested_genes beta standardized_beta se p`. Each model needs a consistent test direction and one row per factor and cell type, including nonsignificant rows. Provide finite raw probabilities from zero through one. The full format also requires a positive gene count, finite coefficients and a positive standard error.
* `--magma` has columns `stage dataset region cell_class cell_type factor fdr`. This file holds **reported adjusted MAGMA values**. Supply the raw tests separately. The requested stratum must contain one unambiguous row for each focal factor and cell. Other strata and unrequested factors are ignored.
* For the comparison of averages include both `--ewce` with the MAGMA table layout and `--published` with the last column named `average_fdr`. Cell classes must agree across the three reports.
* `--alpha` is strictly between zero and one and defaults to 0.05. A value equal to the cutoff is outside the selected set. The command uses full numerical values before display rounding.

A compact example for `factors.tsv` and `raw.tsv` follows.

```tsv
factor	published_factor
F2	SB
F1	NA
```

```tsv
factor	mode	cell_type	test_direction	p
F2	linear	Astrocyte	positive	0.03
F1	linear	Astrocyte	positive	0.3
```

Use the following `reported.tsv` with the command above. The example's larger family yields 0.06 for F2. The focal-only adjustment yields 0.03.

```tsv
stage	dataset	region	cell_class	cell_type	factor	fdr
adult	Study	Cortex	Astro	Astrocyte	SB	0.04
```

### Read existing adapter result files

Replace `--tests raw.tsv` with `--runs runs.tsv` to read [original adapter](ADAPTER.md) exports. The manifest is a plain TSV containing one row per factor and model. Paths resolve against the manifest directory. A file containing both enrichment modes can be selected twice under distinct model names. Match each label and direction to the original log. The result table alone does not prove the test direction.

```tsv
factor	mode	test_direction	enrichment_mode	path
F2	linear	two-sided	Linear	F2/results.tsv
F1	linear	two-sided	Linear	F1/results.tsv
F2	marker	positive	Top 10%	F2/results.tsv
F1	marker	positive	Top 10%	F1/results.tsv
```

Provide the original plain `results.tsv` fields `Celltype`, `TYPE`, `OBS_GENES`, `BETA`, `BETA_STD`, `SE`, `P`, `EnrichmentMode` and `input_level`. Column order and extra columns are allowed. Each selected row must use the same annotation level. Linear tests require COVAR and top-decile tests require SET. All inputs must use compatible references, labels and analysis settings.

## Reading the outputs

* **associations.tsv** contains one row per test with its original fields. `bh_all` is available for all rows. `bh_focal` and all comparison fields apply to focal rows. An unavailable field is `NA`. `class_all` and `class_focal` compare the new adjusted value with the reported MAGMA value. The `mean_class` columns compare the averages.
* **summary.tsv** counts the four possible decisions for each model, family and metric. `family_size` counts tests entering adjustment and `compared` counts matched focal results. The total number of comparisons may be smaller than the family size.
* **manifest.yaml** records the factor mapping, directions, cutoff, counts and file checksums. The manifest cannot validate a user-supplied test direction.

**SKIP3** means a required file is missing. Restore the named file or skip the comparison. **FAIL2** means no result was admitted. Check for a missing or repeated cell, changed archived control, inconsistent label or invalid probability. Preserve the failed attempt and retry in a new output directory.

To reproduce the independent check, run the following command from the repository root with Python 3 and a new JSON path. The [verifier](../../../tools/literature/magma-celltyping/verify_associations.py) checks all 180 rows, 270 adjusted probabilities and 12 summary rows against the retained study inputs with decimal arithmetic.

```sh
python tools/literature/magma-celltyping/verify_associations.py --java java --jar build/cli/omicsmatic-0.4.1.jar --out comparison-check.json
```
