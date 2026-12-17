# STARE numerical review of the human P153 benchmark

`stare` checks the arithmetic of the gABC comparator in
[Sheth et al. (P153)](https://doi.org/10.1038/s41588-026-02695-8).
Supply numerical measurements for existing pairs from a retrospective
human study. Keep identifiers opaque. The command preserves the supplied
pair set and order of first appearance. It does not create candidates,
rank pairs, recommend targets or process genomic files.

```sh
java -jar omicsmatic.jar stare distance --input distances.tsv.gz --out distance-audit
java -jar omicsmatic.jar stare contact --input weights.tsv --out contact-audit
java -jar omicsmatic.jar stare benchmark --input summaries.tsv --out benchmark-audit
```

Each run requires a new output directory and a UTF-8 TSV with a header,
optionally gzip compressed. The results are `summary.tsv` and the table
named after the selected mode. Use nonmissing IDs and finite measurements.

**SKIP3** indicates an unavailable input. Supply a readable table and retry.
**FAIL2** indicates a failed analysis. Check the terminal and, if created,
`WARNINGS.md` and `analysis-status.json`. Correct malformed rows,
duplicate IDs, invalid units or incomplete groups before rerunning in a
new directory. Successful runs may still have warnings about zero weights,
rounded counts or inconsistent published statistics.

## Source and scope

[Supplementary section 11.10, page 41](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/41588_2026_2695_MOESM1_ESM.pdf#page=41)
reports STARE 1.0.4 separately by cell type, the fourth column of a
pseudobulk count table, a 10,000,000-wide window, power-law contacts
and a zero output cutoff. The [scE2G v1.3 rules](https://github.com/EngreitzLab/scE2G/blob/754ce2af985d201cf1a2e3e692aed09d233a16f1/workflow/rules/sc_predictions.smk)
use the per-cluster Neighborhoods products. Its nested ABC dependency
defines the [count output name](https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction/blob/4d57d25b324e5f075d7cb842750b78827f4502dc/workflow/scripts/neighborhoods.py#L551).
The gABC arithmetic comes from [STARE itself](https://github.com/SchulzLab/STARE/blob/ad36c5e82b70f587eefc8a852c09d3956621ec7b/Code/STARE_ABCpp.cpp#L820-L1028).
The scE2G model application and conventional ABC scores are separate methods.

`distance` follows the study's contact calculation. `contact` is an
additional control using supplied final nonnegative weights. Neither
constructs the original windows, measures distances, generates counts,
fits contact matrices or performs expression filtering. The caller must
provide complete original group memberships. A missing whole pair cannot
be detected from a table of the remaining pairs. Removing rows before
normalization can change every value in the affected groups.

## Arithmetic on supplied pairs

The required columns are as follows.

| Column | Meaning |
|---|---|
| `stratum_id` | Independent analysis group, corresponding to one cell type in P153 |
| `left_id` | Count-bearing group within a stratum |
| `right_id` | Group for the final normalization within that stratum |
| `site_id` | Measurement index within a right group, consistent across its pairs |
| `count` | Same nonnegative integer for all observations of a left group |
| `distance` or `contact` | Nonnegative integer distance in the study's base-pair units or final nonnegative contact weight, according to the mode |

One record represents one measurement of a supplied left/right pair.
Use a distinct site ID for every source observation, even if two distances
are equal. Each pair for a given right group must have the same set of
site IDs, each appearing once. A one-measurement group can use `1`.
The distance mode rejects pairs with no measurement within 5,000,000.
It retains the other measurements of eligible pairs. This coarse
consistency check cannot reconstruct the source's endpoint and intersection
rules. Count and distance inputs must fit signed 32-bit integers.
Counts are converted through single precision as in the release's
[`stof` read](https://github.com/SchulzLab/STARE/blob/ad36c5e82b70f587eefc8a852c09d3956621ec7b/Code/STARE_ABCpp.cpp#L455).
Check the `rounded_counts` summary when counts exceed exact float precision.

For each stratum, let A be the supplied count for a left group, c a
measurement weight and S the sum of c across all of that left group's
pairs and sites. In distance mode c = 1 / max(distance, 5000).

1. Allocate A × c / S to each observation.
2. Sum each allocation times its own c within the pair. The resulting
   `product` is A × sum(c²) / S. Averaging c before this multiplication
   changes the result when multiple measurements differ.
3. Divide that product by the sum of products within the right group to
   obtain `gABC`. The right-group total of defined scores is one up to
   floating-point precision.

The table also shows both denominators, site count, mean distance when
supplied, mean contact and mean allocated count (`adapted_activity`).
`scaled_contact` expresses mean contact relative to the maximum mean
within the right group on a 0–100 scale. Output uses double precision.
Original STARE writes eight significant digits.

Rows marked `included` correspond to positive activity at the paper's
zero cutoff. The audit preserves the other rows. A zero count or no
contact contributes zero, marked `zero_activity` where the denominator
is positive. A right group with no total product has `NA` scores and
`zero_denominator` status. Inspect the supplied weights before interpreting
these rows.

## Independent aggregate check

`benchmark` takes one row per published human GWAS comparison and a unique
`id`. Copy the following six fields from the selected aggregate rows.

```text
nVariantsOverlappingEnhancers
nVariantsTotal
nCommonVariantsOverlappingEnhancers
nCommonVariantsTotal
recall
enrichment
```

Supply positive integer overlaps no larger than their totals. Recall is
the first overlap fraction. Enrichment is recall divided by the background
overlap fraction. The command uses the project's existing
[GWAS benchmark](sce2g/GWAS-BENCHMARK.md) statistics and 95% intervals.
The output includes adjusted recall, standard errors and calculated minus
reported differences. A difference above 1e-10 in absolute value flags
the row for review. These aggregate comparisons cannot validate how
specific pairs were originally selected.

## Reproducibility

```sh
python -I -B -X utf8 docs/literature/stare/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out NEW.json
```

Use an existing writable scratch directory. This standard-library verifier
checks seven SHA-256 pins in memory and exercises SKIP3 and FAIL2. It
compares each mode's 450 synthetic observations across 180 pairs with
independent rational calculations, including unequal site weights and
repeated group IDs across strata. The maximum absolute score difference
was below 2e-16. No original executable or full study inputs are required.

The [coarse blood curves](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/3.Benchmarking/GWAS/coarse_grained_analysis/enrichmentRecallCurves/Blood_all.values.tsv.gz)
have 131 STARE records, comprising 43 PBMC5, 44 BMMC5 and 44 pooled rows.
The [fixed comparison](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/3.Benchmarking/GWAS/coarse_grained_analysis/thresholdedPerformanceComparison/Blood_all.variantOverlap.tsv)
adds one. The verifier matched nine statistics on each of 132 rows
within 1e-10. The fine-grained blood comparison lacks STARE.

**The two published tables differ.** At 0.004 the pooled curve and
fixed comparison both report 3,675 overlaps among 17,282 observations.
Their background counts are 1,078,561 and 1,078,565 out of 19,493,220,
giving enrichments of 3.8432816683 and 3.8432674150 respectively.
The verifier checks each against its own counts and preserves the
discrepancy. The public summaries do not establish its cause.
