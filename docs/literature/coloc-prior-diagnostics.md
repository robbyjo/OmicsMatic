# How sensitive is a colocalization result to its priors?

Use `coloc-signals sensitivity` to check the support for a shared causal variant across a range of prior probabilities. This Java command starts from a **complete** five-hypothesis summary. For association testing and signal selection see [coloc-signals](coloc-signals.md). See also the [33 paper uses](coloc-prior-papers.tsv). For the P201 splicing study, see [decision intervals](coloc-intervals.md) and its script versus paper prior comparison. P212 and P219 are covered below.

**Read `WARNINGS.md` before interpreting any pass fraction.** A pass fraction describes the chosen grid. It is not a posterior probability. The rows labeled `SOURCE_ONLY` reproduce arithmetic that involved an invalid probability. Keep those rows for checking the source and withhold them from inference. Review the region size, effective priors, allele alignment and signal overlap.

## Choose the calculation

| Mode | What changes | Decision |
| --- | --- | --- |
| `sensitivity` (default) | Vary p12 on the log scale using the original coloc hypothesis-prior adjustment | Supply `--rule` |
| `p212` | The same adjustment with 100 points, p1 and p2 equal to 0.0001 and initial p12 equal to 0.00001 | H4 ≥ 0.7. The study call also requires lead r² ≥ 0.5. |
| `p219` | Vary all three priors at fixed expression and methylation marginals | H4 > 0.8 |
| `recombine` | Recompute posterior support at given scalar prior triplets with the same underlying evidence | Supply `--grid` and `--rule` |

H0 means neither trait is associated, H1 or H2 means only that trait, H3 means distinct causal variants and H4 means a shared variant. Use the actual **effective** per-variant priors from the fit. Priors requested before intersecting variants may differ from the effective values. Supply scalar priors, fixed comparisons and full-precision posteriors. Use separate runs for changed evidence, variant-specific weights, new signal selection or revised overlap filters.

### Run a general check

```text
java -jar omicsmatic.jar coloc-signals sensitivity --summary examples.tsv --rule "H4 > 3*H3 & H0 < 0.1" --out checked --no-config --no-log
```

Supply a UTF-8 tab-delimited file with this header. The last field shown is the baseline shared prior.

```text
comparison	nsnps	h0	h1	h2	h3	h4	p1	p2	p12
region1	500	0.01	0.02	0.03	0.24	0.70	1e-4	1e-4	1e-5
```

Use distinct comparison identifiers, at least two shared SNPs, probabilities in [0,1] summing to one within 1e-8 and positive priors below one. Keep the original precision. Use literal tabs and no quoting. Text input may be gzipped with a `.gz` suffix.

* A native [ABF workflow](../vignettes/coloc-abf-workflow.md) `summary.tsv` in field/value form already contains the effective priors.
* For a complete `coloc-signals` `signals.tsv` or an R summary with `nsnps` then `PP.H0.abf` through `PP.H4.abf` in order, supply `--p1`, `--p2` and `--p12`. The latter can start with a `comparison` column. Inspect upstream warnings and exclusions first. All rows in that file must have the same effective priors. The signals key joins group, comparison and both signal IDs with a reserved vertical bar.
* A decision rule supports H0 through H4, decimal constants, parentheses, arithmetic, comparisons and the logical operators `&` and `|`. Use quotes around rules in the shell. For instance `"H4 > 0.9 & H4/H3 > 3"` requires both. An indeterminate final comparison fails. No supplied code is executed.
* Use `--points` from 2 to 10,000 (default 100) in sensitivity mode. Limit each batch to 100,000 comparisons and ten million grid points. Select a one-based `--plot-row` (default 1) and use a new output path.

The [coloc sensitivity function](https://github.com/cran/coloc/blob/e6734e0af003b43f371bbe8b728d89b93b3ed1da/R/sensitivity.R) assigns H1 through H4 prior masses of n p1, n p2, n(n−1) p1 p2 and n p12. H0 gets the remainder. Multiply each baseline posterior by its new-to-old prior ratio and normalize the five results. At large n the H0 remainder can become negative. An exactly zero baseline denominator fails.

The grid runs from p1 × p2 to the smaller marginal prior, inclusive. The original implementation actually uses p1 as its upper limit and rejects values above p2. Java therefore rejects p1 > p2 in this mode. Java sets the endpoints exactly. R can reject a grid when its logarithmic transformation crosses a bound by roundoff. Check endpoint warnings. The [coloc vignette](https://chr1swallace.github.io/coloc/articles/a04_sensitivity.html) explains the interpretation of these choices.

## Reproduce the muscle study table

Download [Wilson et al. Table S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC12614742.2/mmc2.xlsx) as `P212.xlsx`. From the repository root, run the following with Python 3.11 or later and the JAR. The [preparation script](../../tools/literature/coloc_prior/s7.py) checks the workbook digest and uses the original five posteriors, count and lead r². It excludes the published answers from the Java input. The number after `S7-` is the original Excel row.

```text
python -B tools/literature/coloc_prior/s7.py --workbook P212.xlsx --out s7.tsv
java -jar omicsmatic.jar coloc-signals sensitivity --summary s7.tsv --mode p212 --detail gzip --plot-row 1972 --out muscle --no-config --no-log
python -B tools/literature/coloc_prior/s7.py --workbook P212.xlsx --check muscle
```

All **4,506 sensitivity fractions and all 4,506 calls** matched, including 2,252 positive comparisons and 1,342 distinct positive eGene IDs. The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) used coloc 5.1.0.1. This reconstructs the published summary decisions. It does not refit the underlying associations. The match is consistent with the chosen baseline and 100 shared priors from 1e-8 to 1e-4. The reported fractions alone cannot establish a unique prior grid.

**Source limitations matter.** Of 4,506 comparisons, 147 have a negative baseline H0 prior and 152 encounter a negative H0 prior on the grid (14,730 points). At 95 points in five comparisons the H0 posterior itself is negative. Inspect S7 rows 1976, 3485, 3766, 4087 and 4423. The example plots the first of those rows. The source decision remains visible. A zero input posterior can reflect precision loss and cannot recover missing evidence.

Table S9 omits H0. The verifier keeps it separate and tests only the approximation that scales H4 by p12 divided by the baseline and holds the combined remainder fixed before normalization. Using 0.7 reproduces 179 muscle and 88 islet fractions, with 312 of 332 adipose and 109 of 110 liver fractions differing. A diagnostic 0.5 threshold reproduces those two tissues' fractions. The authors' exact sensitivity settings remain unresolved. Keep the published 0.7 call threshold. The muscle comparisons repeat S7 data.

## Vary all three priors

```text
java -jar omicsmatic.jar coloc-signals sensitivity --summary pairs.tsv --mode p219 --out skin --no-config --no-log
java -jar omicsmatic.jar coloc-signals sensitivity --summary pairs.tsv --mode recombine --grid grid.tsv --rule "H4 > 0.5" --out chosen --no-config --no-log
```

In the [skin study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393713/) trait 1 is expression and trait 2 is methylation. Use A = 13,550 / 5,275,301 and B = 63,976 / 5,253,496. At each of 10%, 25%, 50% and 75% of A for the shared prior, take p1 = A − p12 and p2 = B − p12. This uses the reported counts at full precision. The authors chose 75% based on the comparison across pairs in [Figure S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC11393713.1/mmc1.pdf). No selection is inferred from one pair. Original pair-level data were unavailable.

For an explicit grid use the columns `p1`, `p2`, `p12` with 2 to 10,000 rows in strictly increasing p12 order. Both modes use the [scalar combine.abf factors](https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/R/claudia.R) 1, p1, p2, p1 × p2, p12. Reweight the supplied posterior by the ratio of new to old factors in log space. This is conditional on the same evidence and retained pairs. It leaves out any new variant filtering, automatic prior adjustment or model fitting. These factors are unnormalized, so the hypothesis prior columns are `NA`.

## Review and validation

* `decisions.tsv` records original decisions, the number and fraction passing across the full grid, valid-point counts and audit status. The P212 study call is separate. `sensitivity.tsv` contains every point. Choose `--detail gzip` for compressed output or `--detail summary` to omit that table. `sensitivity.svg` shows the selected comparison, original shared prior and decision shading. See `manifest.yaml` for input hashes.
* **SKIP3** means restore missing files or skip the comparison. **FAIL2** means check the indicated row, priors, decision rule and numerical limits. Retry in a new directory. Check `analysis-status.json` and `WARNINGS.md` before reading results.
* The [verifier](../../tools/literature/coloc_prior/compare.py) checks 451,442 grid points against [R controls](../../tools/literature/coloc_prior/reference.R). These include 450,600 S7 points with the original 5.1.0.1 functions, 800 points on two package examples and six FinnGen endpoint pairs across versions 5.1.0.1, 5.2.3 and 6.0.3, and 42 direct `coloc.bf_bf` recombinations of six synthetic pairs. Decisions must agree exactly and absolute numeric error must not exceed 1e-10. These controls do not reproduce the skin cohort.
* We acknowledge the participants and investigators of [FinnGen](https://doi.org/10.1038/s41586-022-05473-8). The four R12 LDLR slices have 535 variants each. Potentially overlapping endpoints are computational controls only.

For the full check, put the files in the [input manifest](../../tools/literature/coloc_prior/inputs.json) in one folder. For FinnGen supply the original ZIP or the four byte-verified `ENDPOINT.tsv` slices. For each `source_urls` entry, use the corresponding endpoint name and R12 URL with `tabix -h ORIGINAL_URL 19:11080000-11140000 > ENDPOINT.tsv` in a binary-safe shell. Keep the exact header and LF line endings. See [FinnGen data access](https://www.finngen.fi/en/access_results). The check uses R with coloc 5.2.3 and data.table. No additional software is needed for the Java calculation itself. Substitute executable paths, the JAR and a new report path.

```text
python -B tools/literature/coloc_prior/compare.py --inputs reference --java JAVA --jar JAR --rscript RSCRIPT --report comparison.json
```
