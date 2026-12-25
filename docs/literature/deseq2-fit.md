# Fit DESeq2 count models and compare nested designs

Use `deseq2-tools fit` with raw integer counts, an explicit model matrix and either a named coefficient or a [numeric Wald contrast](deseq-contrast.md). This command fits negative-binomial models in Java, runs Wald or likelihood-ratio tests (LRTs), computes Cook’s distances and adjusts P values across the family. For [already fitted coefficients](deseq2-wald.md) use `deseq2-tools wald`. For formulas, factor-level and list contrasts, prior fitting, shrinkage or transformations, use the [original R workflow](../../examples/deseq2-inference/README.md).

**Check before running.** Supply the entire family to be tested. Collapse technical replicates according to the experimental design. Match sample order exactly. Use a fresh output directory. A skipped or failed run withholds all result tables.

## Start with a two-group example

Save the following three tab-separated files as UTF-8. The first column of `counts.tsv` identifies genes. Each subsequent column identifies one sample.

```tsv
gene	C1	C2	C3	C4	T1	T2	T3	T4
up	8	12	9	11	36	44	38	42
down	42	39	44	35	6	9	11	14
flat	20	19	22	19	21	19	18	22
empty	0	0	0	0	0	0	0	0
```

In `design.tsv`, the coefficient `treated` describes treated versus control on the log2 scale. Include your own intercept if appropriate.

```tsv
sample	Intercept	treated
C1	1	0
C2	1	0
C3	1	0
C4	1	0
T1	1	1
T2	1	1
T3	1	1
T4	1	1
```

The `dispersions.tsv` values below are illustrative. Use gene-specific dispersions from the full design for a real analysis. Only all-zero rows may have missing dispersions.

```tsv
gene	dispersion
up	0.12
down	0.20
flat	0.10
empty	NA
```

```sh
java -jar omicsmatic.jar deseq2-tools fit --counts counts.tsv --design design.tsv --size-method ratio --dispersions dispersions.tsv --coefficient treated --out wald --no-config --no-log
```

To test whether the group term improves the fit, save just the first two columns of the design as `reduced.tsv`, retaining the header and sample IDs.

```sh
java -jar omicsmatic.jar deseq2-tools fit --counts counts.tsv --design design.tsv --size-method ratio --dispersions dispersions.tsv --coefficient treated --test lrt --reduced reduced.tsv --out lrt --no-config --no-log
```

The default Wald test uses an unshrunken log2 coefficient, its standard error and a normal reference. For a directional hypothesis such as a decrease use `--alternative less`. A positive `--lfc-threshold` changes the null hypothesis. See the [Wald guide](deseq2-wald.md) for alternatives.

The LRT compares two full-rank matrices on the same samples and offsets, with the same dispersions. The reduced column space must be strictly contained in the full column space. The reported P value tests every term removed together, with degrees of freedom equal to the difference in rank. The displayed effect is the requested full-model coefficient. Wald alternatives and thresholds are invalid with LRT. Check any negative likelihood gains, which retain their sign and have P equal to one.

## Choose normalization and dispersion inputs

Choose one way to supply **multiplicative** normalization factors.

- `--size-method ratio` or `--size-method poscounts` computes sample factors using the native median estimator for `estimateSizeFactorsForMatrix`. Use positive-count normalization only when justified by the design.
- `--size-factors file.tsv` requires columns `sample` and `sizeFactor` in the order of the count columns.
- `--normalization-factors file.tsv` requires the count layout and both sets of identifiers in order. Each factor must be positive and finite. Preserve the representation used for the original fit. DESeq2 can estimate slightly different dispersions from a repeated matrix and a vector.

Supply fixed dispersions as above, or use `--estimate-dispersions parametric`, `local` or `mean` with `--rscript PATH`. Check the actual trend in `manifest.yaml` because DESeq2 can change a parametric fit to local. The full design determines the dispersions for both models.

```sh
java -jar omicsmatic.jar deseq2-tools fit --counts family.tsv --design design.tsv --coefficient treated --size-method ratio --estimate-dispersions parametric --rscript /path/to/Rscript --alternative less --out directional --no-config --no-log
```

**When R is needed**, use an authorized installation of DESeq2 1.52.0 visible to `Rscript --vanilla` through `R_LIBS`. We checked R 4.6.1. The worker uses local numeric inputs and never installs software. The timeout defaults to 600 seconds per call. With supplied dispersions the Java path needs R only for unstable or nonconverged rows. It sends those rows together for the original optimizer. If the runtime is unavailable, preserve the family and skip the analysis until it can be run in an eligible environment. Do not omit difficult rows and recompute the multiple-testing correction.

## Replace influential counts and refit affected genes

**Replacement is off unless requested.** Use `--min-replicates-for-replace 7` for the usual [DESeq2 1.52.0](https://bioconductor.org/packages/3.23/bioc/html/DESeq2.html) threshold. Use `off` to retain the initial counts. This option is independent of `--cooks false`, which disables result masking only. The threshold is an integer of at least three. Samples must have identical rows across **every** column of the full design. Collapse technical replicates before counting biological replicates.

```sh
java -jar omicsmatic.jar deseq2-tools fit --counts family.tsv --design design.tsv --coefficient treated --size-method ratio --estimate-dispersions parametric --min-replicates-for-replace 7 --rscript /path/to/Rscript --out refitted --no-config --no-log
```

**Use a complete count family for estimation.** Supply `--estimate-dispersions parametric`, `local` or `mean`. Fixed dispersions lack the fitted trend and prior required for refitting. If R or DESeq2 1.52.0 is unavailable, the analysis is skipped (exit 3). Check `WARNINGS.md`, point `--rscript` to an eligible installation, set `R_LIBS` to its library and rerun in a new directory. Exit 2 means to correct the input or execution error first. Never proceed with a partial family.

1. Java checks the **original** Cook’s distances against the F cutoff. When any design cell qualifies, a high distance in any sample flags the gene. Only qualifying samples can have counts replaced.
2. For each affected count Java takes the mean of the original normalized counts across all samples after trimming 20% from each end. It multiplies by that sample’s normalization factor and truncates to an integer. The original input is unchanged.
3. DESeq2 estimates gene-wise and posterior dispersions for flagged, nonzero rows with the original family trend and prior. Java refits the full model and, for LRT, the reduced model. Refits use the package default minimum fitted mean of 0.5 even if the initial fit used a different `--minmu`. A gene that becomes all zero gets effect, standard error and statistic zero and P equal to one before adjustment.
4. If at least one nonzero row was refitted, every gene’s maximum is recomputed with eligible replacement columns set to zero. If all columns qualify, this maximum is missing throughout. Result masking still considers the remaining cells with at least three replicates. Independent filtering and adjustment use the updated means and tests.

| Additional table | How to read it |
| --- | --- |
| `replaceable.tsv` | Check which samples reached the threshold. A continuous covariate can leave no qualifying groups. |
| `replacements.tsv` | Each assignment includes sample ID, original count, assigned count and original distance. An assignment can leave the value unchanged. |
| `replacement-counts.tsv` | Complete count matrix after assignments, in original order. |
| `refit.tsv` | Every flagged gene and its assignment and change counts. A gene with zero assignments can still be refitted. `replaced-zero` indicates a newly empty row. |

Read `mu.tsv`, `hat.tsv` and `cooks.tsv` as **original** model diagnostics. The reported dispersion, test, deviance and iteration count reflect the refit where performed. The replacement tables contain sample-level values and should stay private. When checking numeric contrasts with a custom `--minmu`, pass the same value to both `DESeq()` and `results()` in R.

### Paper context and verification

[P029](https://pmc.ncbi.nlm.nih.gov/articles/PMC7618714/) reports default settings in 1.48.1. [P098](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649585/) describes Wald tests and adjusted P values, [P215](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480806/) compares groups using raw counts, and [P228](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696504/) collapses technical replicates. These statements alone do not establish which counts were replaced. Keep replacement off for the reported [R045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) setting. See the script differences below.

The [reference script](../../tools/literature/deseq2_refit/reference.R) runs nine simulated controls and the 14,599-gene pasilla example included with DESeq2. The measured example uses a threshold of three to exercise replacement with seven libraries. These are software comparisons. The study cohorts were not reanalysed. The [comparison report](deseq2-fit/REFIT.json) records versions, checksums and per-case differences. With `JAVA_HOME` and `R_LIBS` configured, run the following from the repository root using fresh output paths.

```sh
Rscript --vanilla tools/literature/deseq2_refit/reference.R controls
python tools/literature/deseq2_refit/check.py --jar omicsmatic.jar --rscript /path/to/Rscript --controls controls --out checks --report comparison.json
```

### Try the measured example

After generating the reference controls, inspect the measured example with the following command. This threshold includes both the three treated and four untreated libraries. It is a test setting. Choose a threshold for your own analysis before looking at results.

```sh
java -jar omicsmatic.jar deseq2-tools fit --counts controls/pasilla/counts.tsv --design controls/pasilla/design.tsv --size-factors controls/pasilla/size-factors.tsv --coefficient treated --estimate-dispersions parametric --min-replicates-for-replace 3 --rscript /path/to/Rscript --out pasilla-check --no-config --no-log
```

The comparison found one changed count and one refitted gene. Check `refit.tsv` and `replacements.tsv` before interpreting the results. Across all ten cases the comparison requires matching missing values, selected genes, integer counts, iterations and audit decisions. The maximum allowed scaled numeric difference is 10⁻⁸.

## Read the output

| File | What to check |
| --- | --- |
| `results.tsv` | One row per gene in input order. Originally all-zero rows have a zero base mean and missing estimates and tests. |
| `selected.tsv` | Adjusted P strictly below `--alpha` (default 0.1), in input order. |
| `audit.tsv` | All-zero rows, Cook’s exclusions, full and reduced optimizer retries, independent filtering and selection. |
| `mu.tsv`, `hat.tsv`, `cooks.tsv` | Fitted count means, leverages and Cook’s distances from the full design. |
| `diagnostics.tsv` | Maximum eligible Cook’s distance, minus twice the full log likelihood and full-model iterations. |
| `dispersions.tsv`, optional `size-factors.tsv` | Values used by the models. |
| `manifest.yaml`, `analysis-status.json`, `WARNINGS.md` when present | Parameters, runtime versions, hashes, disposition and required actions. Check the R logs if used. |

The default Cook’s cutoff uses the 99th percentile of F with model and residual degrees of freedom. Only samples in design cells with at least three replicates enter the maximum. Replacement requires an explicit threshold. Check designs with continuous covariates for a lack of eligible cells. The explicit matrix workflow omits formula-specific outlier exceptions. Use `--cooks false` only with a documented reason. Independent filtering uses base means and the DESeq2 1.52.0 selection rule. With `--filtering false` BH adjustment uses all available P values.

**SKIP3** means restore the missing inputs or configure the specified runtime. **FAIL2** means correct the invalid order, count, model, options or execution failure. Read the reported cause and use a new destination for the next attempt. An existing destination is preserved.

## Evidence and scope

The [catalog](catalog-20261224/README.md) records 44 DESeq2 uses in 42 papers. [Comparison results](deseq2-fit/RESULTS.json) include source identifiers, paragraph checks and numeric errors. A term in a paragraph provides context. It does not establish that a paper used every option supported here.

- [P228, Smith–Magenis syndrome](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696504/) reports two-sided Wald tests and a directional comparison for chromosome 17p. The independent software check uses [Zenodo 15391244](https://zenodo.org/records/15391244), the neuron comparison, raw counts and the condition table. We interpreted the ten-count rule as a total across 20 columns of 58,143 input rows. We summed technical replicates by removing the final letter suffix, retaining three control and four SMS samples. We used a condition-only model, a one-sided decrease for SMS, all 36,923 retained rows including ERCC, no replacement, and alpha 0.1. This checks agreement with R under stated assumptions. It does not reconstruct the authors’ chromosome-specific results.
- [R045, PTSD](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) describes an LRT in DESeq2 1.46.0 with `minmu=1e-6` and no automatic replacement. The [analysis script](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/RNA/DESEQ2_DEG.R#L93-L135) includes age at death, postmortem interval, RNA integrity, sex, race and condition. It omits explicit values for these two settings and the filtering details differ. Our simulated comparison removes condition, uses the reported floor and runs against 1.52.0. It uses no study participants.
- The native implementation follows the [model fit](https://github.com/bioc/DESeq2/blob/16aeab6d6158bd8cbb8e98764c2f33399b1a3fd3/R/fitNbinomGLMs.R#L29-L236), [weighted QR updates](https://github.com/bioc/DESeq2/blob/16aeab6d6158bd8cbb8e98764c2f33399b1a3fd3/src/DESeq2.cpp#L283-L470) and [LRT](https://github.com/bioc/DESeq2/blob/16aeab6d6158bd8cbb8e98764c2f33399b1a3fd3/R/core.R#L1793-L1998) for unweighted full-rank matrix fits. `--minmu` defaults to 0.5. The floor applies during iteration and uncertainty calculations. The final fitted means and likelihood use the unfloored model.

To repeat the comparison, install the [reference package](https://bioconductor.org/packages/3.23/bioc/html/DESeq2.html) only where allowed, obtain `bulkRNA-seq.zip` from the record above and use Python 3.11 or newer. The [verifier](../../tools/literature/deseq2_fit/verify.py) checks the archive SHA-256 and launches the [R controls](../../tools/literature/deseq2_fit/reference.R). Use a private new output directory. The comparisons require identical row order, missing-value states, iteration counts and selected IDs, and scaled numeric differences no larger than 10⁻⁸. The local R session issued a warning that matrixStats was built under R 4.6.2.

```sh
python tools/literature/deseq2_fit/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --archive bulkRNA-seq.zip --out checks
```
