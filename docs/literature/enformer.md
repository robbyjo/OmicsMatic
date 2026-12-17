# Enformer numerical summaries for R040

[Namba et al., Nature (R040)](https://doi.org/10.1038/s41586-025-10054-6) used Enformer predictions. This Java command checks anonymous numerical summaries from that analysis. It takes already computed numbers. It does not load a model, make predictions or evaluate biological inputs.

**The published count cannot be reproduced at the displayed precision.** [Supplementary Note 7, lines 265–275](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=17) reports 21 of 29,356 pairs above an absolute log2 fold change of 0.1. It points readers to Table 15. The [released workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx) places the predicted log2 fold changes in `TableS16!M5:M64`. All 60 listed values exceed 0.05 in magnitude. **19 strictly exceed 0.10 and two equal 0.10** in magnitude. Both ties read `-1.00e-01`. The two ties could account for the discrepancy if the original magnitudes were higher. Verification requires unrounded values. The workbook column represents a selected subset.

## Compute effects

```sh
java -jar omicsmatic.jar enformer effects --input bins.tsv --out new-effects
```

Use your installed JAR name. Supply a UTF-8 TSV with a header and only these eight columns. Gzip input is supported. Each row contains two sets of four central predictions measured on the same scale. Keep the inputs anonymous.

```tsv
ref_1	ref_2	ref_3	ref_4	alt_1	alt_2	alt_3	alt_4
1	2	1	4	0	0	0	16
```

[Supplementary Methods, lines 650–652](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=37) describe averaging the four values on each side before taking the base-2 logarithm of the ratio. This example gives means of 2 and 4, a mean difference of 2 and a log2 fold change of 1.

`effects.tsv` retains one-based input order, both means, their signed difference, log2 fold change and a state. The signed difference follows the [upstream raw summary expression](https://github.com/google-deepmind/deepmind-research/blob/11c2ab53e8afd24afa8904f22fd81b699bfbce6e/enformer/enformer-usage.ipynb) restricted to the supplied values. Only the log2 fold change enters the R040 threshold counts. Means use decimal arithmetic. The log ratio uses a relative difference near equality and a scaled ratio otherwise.

**Zero means require review.** If either mean is zero, the row keeps its arithmetic difference and reports `NA` for the log ratio. The state identifies which mean was zero. This convention avoids silently introducing a pseudocount or counting infinite values. The paper does not specify a zero policy.

## Audit reported values

```sh
java -jar omicsmatic.jar enformer audit --input reported.tsv --out new-audit
```

Supply one column named `log2fc` of finite signed decimals. Scientific notation is accepted. This mode produces aggregate counts only. Both modes write `summary.tsv` with the number of supplied rows, finite and undefined effects, and separate counts above and equal to each absolute cutoff. The denominator is limited to the supplied rows. Repeated values are retained.

**Check `analysis-status.json` and any `WARNINGS.md`.** SKIP3 means the required input was unavailable. Restore it and retry in a new directory. FAIL2 means validation failed. Check header names, row lengths and numeric entries. Remove extra columns. Supply complete finite decimal values within floating-point range. Prediction inputs must be nonnegative. A missing value or malformed row stops the run without publishing partial tables.

## Verification

```sh
python -I -B verify.py --source local-cache --java /path/to/java --jar /path/to/omicsmatic.jar --out new-report.json
```

Run [verify.py](enformer/verify.py) with Python 3.11 or later and NumPy. It verifies SHA-256 digests of the supplement, workbook and upstream notebook. Missing files are read from their pinned public URLs. The report records the source URLs, hashes and JAR digest. If unavailable, skip this comparison and restore those files or install NumPy in a permitted environment. Java execution needs neither Python nor the publications.

The verifier checks the exact numeric statement in the pinned notebook and independently evaluates that subtraction on synthetic numbers in NumPy. It uses 60-digit decimal arithmetic to check the paper's log ratios. Across 261 synthetic rows, 522 means and 261 differences agreed exactly. All 258 finite log ratios agreed within 9 × 10⁻¹⁶. Three zero-mean rows produced the documented warning. The PDF formula and note counts were transcribed manually. Only the reported effect column enters the public calculation. No original four-bin values were available to reproduce individual study estimates.
