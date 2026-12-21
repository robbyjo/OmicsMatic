# From DDA peptide intensities to protein comparisons in Java

Use `msstats summarize-native` for single-fraction, light-label, data-dependent acquisition (DDA) measurements. It implements a subset of [MSstats 4.8.7 dataProcess](https://github.com/bioc/MSstats/blob/81aae3b/R/dataProcess.R) in Java. The resulting protein table goes straight into [compare-native](WORKFLOW.md). Neither command needs R.

**Before starting, confirm the fraction and design.** Each run must have one condition, one subject and the same single fraction. If Fraction is absent Java assumes a single fraction. It cannot infer fractions from peptide overlap. For uncertain fractions, labeling, technical repeats across multiple subjects or paired designs use the [original MSstats workflow](WORKFLOW.md) and check its design assumptions. If the required runtime is unavailable, skip that analysis until it can be installed.

## Commands

Use fresh output directories. The first two commands form a complete analysis for a supported fixed-effects design. The third shows an alternative normalization for sensitivity checks.

```sh
java -jar omicsmatic.jar msstats summarize-native --features features.tsv --out summary
java -jar omicsmatic.jar msstats compare-native --runs summary/results/protein-runs.tsv --contrasts contrasts.tsv --out comparison
java -jar omicsmatic.jar msstats summarize-native --features features.tsv --normalization quantile --out quantile
```

- Supply a plain or gzipped tab-separated feature table. The single-fraction `msstats-input.tsv` from artMS conversion can be used when the labels and mappings meet these constraints. Provide ProteinName, PeptideSequence (or PeptideModifiedSequence), PrecursorCharge, FragmentIon, ProductCharge, IsotopeLabelType, Condition, BioReplicate, Run and Intensity. Include Fraction if known. Use L for light label, literal NA for missing raw abundance and consistent transition identifiers. Input intensities are linear. Export sufficient digits for round trips.
- Each peptide, precursor charge, fragment and product charge combination identifies one feature owned by one protein. Resolve shared or duplicate feature measurements before running. Join external data by `originalRUN`. The consecutive RUN numbers follow condition, subject and run order, with numeric sorting for canonical nonnegative integer IDs and lexical sorting otherwise.
- For `compare-native`, supply a tab-separated matrix starting with Label followed by one column per condition. Each named row contains signed, zero-sum weights. For example, B minus A uses weights −1 and 1 in columns A and B. Use one subject overall or independent subjects measured once. Inspect the issue column before interpreting any P value.

## What to review

**Read WARNINGS.md whenever present.** Exit 3 skips a missing input. Restore it and retry in a new directory. Exit 2 indicates an invalid request or failed fit. Check the flagged protein, field, fraction, run mapping, intensity range and design. An undefined cutoff, singular fit or excessively large fit requires review. A failed analysis cannot support conclusions.

1. `results/processed-features.tsv` shows the measured intensities, log2 abundances, censoring flags, fitted predictions and completed values. Values below one are set to one before log transformation. A missing observation remains distinct from a measured zero. Features need at least three raw intensities above one. The retained design is balanced with missing cells.
2. Select median equalization (default `equalizeMedians`), `none` or `quantile`. Quantile normalization needs two observed features per run. The cutoff uses the lower quartile minus the distance from the upper quartile to the 99.9th percentile. A zero interquartile range is rejected. Features need two observations at or above the cutoff for the protein model.
3. `results/summaries.tsv` gives eligibility, fitted scale, iterations and imputation counts per protein. For eligible cells the Gaussian left-censored model uses run and feature effects, a censoring limit of 0.99 times the minimum observed log abundance for that feature and fitted locations for imputation. The solver is limited to 3,000 terms and an additional heap budget. Do not count predictions as observed values.
4. `results/protein-runs.tsv` contains log2 summaries after row-first [median polish](https://github.com/bioc/MSstats/blob/81aae3b/src/median_polish.cpp) and the counts used in the comparisons. Check more50missing. Entirely unmeasured protein-runs can be omitted. Never fill them with zero. The second command writes `comparison/results/comparisons.tsv`.

## Evidence and limits

[P032](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) used MSstats through artMS for human MED12 pulldowns. Repeating that analysis needs the original quantitative features, sample mapping, processing settings and contrasts. Interaction scores or spectral counts alone cannot recover them. MaxQuant execution remains skipped.

The [DDARawData standard](SPIKEIN.md) has six proteins, 115 features and 18 runs. Checks against MSstats 4.8.7 and MSstatsConvert 1.10.5 cover all three normalization modes. Each mode yields 2,070 feature cells, 107 protein-run summaries and 90 pairwise comparisons. Bovine run 9 has no usable summary. The numbers of imputed cells are 685 with no normalization, 686 with median equalization and 684 with quantile normalization. Across all modes the maximum absolute difference in log2 intensities and fold changes was below 1.5 × 10⁻¹⁴. The largest difference across all comparison statistics was below 5.2 × 10⁻¹³. This check covers the standard and fixed-effects designs only.

To repeat the check, restore the [pinned reference](SPIKEIN-REFERENCE.json) and use the matching R packages with their dependencies. Run [summary_reference.R](../../../tools/literature/msstats/summary_reference.R) from an empty reference directory with Rscript --vanilla. Then run the [Python 3.11+ verifier](../../../tools/literature/msstats/verify_summary.py) from the repository root.

```sh
python tools/literature/msstats/verify_summary.py --jar omicsmatic.jar --reference reference --out verification.json
```

The verifier checks unique keys, missing values, predicted and normalized abundance, sample identity, counts, log2 fold changes, standard errors, t statistics, degrees of freedom, P values, BH adjustments and 95% intervals. Its absolute tolerance is 10⁻⁹. It also compares the two previously saved modes against the committed tables. Keep the reference directory separate from any research data.
