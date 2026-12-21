# Check precomputed REVEL scores against human study tables

Use `revel` to analyze supplied scores, compare published two-by-two tables or audit a threshold rule. All three operations run in Java. They do not run the original predictor, identify causal variants or provide clinical interpretation. The [score provider](https://sites.google.com/site/revelgenomics/downloads) permits noncommercial use of its scores. Check your rights before using other inputs. No score distribution is bundled.

**Read WARNINGS.md and analysis-status.json before using output.** Missing files produce SKIP3. Restore the input and retry with a new results directory. For FAIL2, correct the indicated column, duplicate, range or option first. Invalid or incomplete runs publish no result tables. Use tab-separated files with headers, one assembly and one transcript-selection policy per analysis. Keep individual records in private storage.

## Run the three examples

The [verifier](../../tools/literature/revel/verify.py) uses Python 3.11 or later with the standard library. It downloads the two [pinned public workbooks](../../tools/literature/revel/references.json), checks their sizes and SHA-256 digests, compares the results and optionally writes the three example inputs. Run it from the repository root. Replace `omicsmatic.jar` with your executable JAR path. For offline validation use `--refs DIR` with verified P103.xlsx and R010.xlsx files. Omit `--examples` for a summary alone. The optional examples include study-level rows with sequential unit numbers and should stay private.

```sh
python -B tools/literature/revel/verify.py --jar omicsmatic.jar --out comparison.json --examples data
java -jar omicsmatic.jar revel severity-odds --input data/P103-odds.tsv --out odds
java -jar omicsmatic.jar revel benchmark --input data/P103-ap.tsv --score score --label label --unit unit --max-positives 2982 --out ranking
java -jar omicsmatic.jar revel route --input data/R010.tsv --out transfer
```

## P103 severity and ranking

The [Nature Genetics study](https://doi.org/10.1038/s41588-025-02400-1) supplies the counts, comparisons and scores in [Supplementary Tables 1, 4 and 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/41588_2025_2400_MOESM3_ESM.xlsx).

* **severity-odds** requires `phenotype model a b c d` with nonnegative counts. Use one row per model and phenotype, including one named REVEL per phenotype. Preserve the authors’ orientation. The odds ratio is (a × d) / (b × c). A zero cell leaves log-Wald inference undefined. Check odds.tsv and pairwise.tsv. Pairwise Wald tests apply the published calculation without estimating correlation between models. Fifty published matrix cells show zero where the stable tail calculation is positive. Use the stable tail for numerical work.
* **benchmark** takes a raw REVEL score from 0 to 1 and a binary outcome. Supply the unit column for repeated observations. Within each optional `--group`, a unit must have one label. Each unit contributes its largest observed score. A unit missing every score is counted separately. Without a unit column each row is independent. Inspect metrics.tsv and precision-recall.tsv for missingness, ties and empty classes. Supply a positive cap only when the study defines it.

The verifier checks all 40 odds ratios and 722 published comparison cells, including 74 involving REVEL. The odds ratios for REVEL are 0.652765 for death and 1.181679 for onset. These are comparisons of supplied count tables. The original phenotype linkage and cutoff derivation are outside this analysis.

The all-case check preserves 26,658 observations and groups them by cohort and subject. Of 18,794 units, 1,169 have no score. The remaining 15,135 cases and 2,490 controls produce 996 distinct thresholds. Ordinary average precision is 0.89692636 and ROC AUC is 0.58625470. At 0.759 the case count jumps from 2,979 to 2,996. Capping the positive increment alone gives 0.941351439. Capping the precision numerator at 2,982 and keeping both tied controls gives **0.941351110**, matching Table 1 to its printed precision. Use `capped_precision_average_precision` for that comparison.

**The diagnosed-only value remains unverified.** The published 0.909810837 uses a different subset. Obtain the original selection and scoring rules before using it as a benchmark. Do not interpret the all-case result as a replication of the diagnosed subset.

## Population studies and the transfer test

[P194](https://doi.org/10.1016/j.ajhg.2026.05.013) and [P220](https://doi.org/10.1016/j.ajhg.2025.08.013) define a score route for selected protein-altering consequences. [P210](https://doi.org/10.1016/j.ajhg.2026.04.005) uses the same numerical cutoffs with its own annotation rules. **Check LOFTEE, splice, indel and transcript rules independently.** This command covers one route only.

Supply `id gene consequence revel cadd_phred`. Use a distinct allele identifier and gene pair for each selected transcript. The five eligible terms are `missense_variant`, `start_lost`, `stop_lost`, `inframe_insertion` and `inframe_deletion`. Use `synonymous_variant` for the control or `other` for a reviewed ineligible consequence. Supply one raw score per column. Mark absent values with NA, a period, a dash or an empty field.

In route.tsv the flags show each inclusive comparison, even on ineligible rows. Read the final route column. An eligible row passes with **REVEL ≥ 0.773 or CADD PHRED ≥ 28.1**. A row falls below only when both numbers are present and below their cutoffs. Otherwise it remains unresolved. Do not substitute zero for a missing score.

The [R010 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12513840.1/41588_2025_2355_MOESM4_ESM.xlsx) supplies an independent transfer check. Among 4,131 associations, 200 unique missense or synonymous annotations are consistent across repeats. Of 189 missense rows, 92 pass, 96 fall below and one remains unresolved. All 11 synonymous controls are ineligible. [R010](https://doi.org/10.1038/s41588-025-02355-3) used a different rule, REVEL > 0.5 or CADD > 20, giving 172 passes. Neither count recovers the original population studies’ complete burden sets.
