# TMT reporter precision and permutation decisions

For export rounding checks, [compare all balanced permutations with seeded shuffles](perseus/balanced.md) using `--permutations all`. Review the seed rules before running.

Use `maxquant-tmt precision` to see how rounding of exported corrected reporter intensities could affect a two-group comparison. The program reads MaxQuant protein groups and runs in Java. It needs no figure or peptide assignments.

**Licensed MaxQuant execution remains skipped.** Supply a complete TMT10 `proteinGroups.txt` from your permitted data source. The command cannot establish the original pre-export precision, identify peptides or rerun the raw search. Check `WARNINGS.md`, `analysis-status.json` and `summary.tsv` before interpreting any selections.

```sh
java -Xmx2g -jar omicsmatic.jar maxquant-tmt precision --groups proteinGroups.txt --out precision-check
```

The default P144 comparison uses `--channels 3,5,7,2,4,6 --digits 5 --permutations 250 --t-seed 7`. Use six distinct channels from 1 through 10. The contrast is the first triplicate minus the second. The seed is nonnegative. Give a fresh output path. Up to 100,000 draws and 100 million permuted rows per profile are supported.

## Read the result

1. Verify the design and the ten corrected reporter columns. Inspect the eligible and complete group counts in `summary.tsv`. We exclude reverse, contaminant and site-only rows, require a unique peptide and keep only groups with positive signals in **all ten** channels. The [article](https://doi.org/10.1038/s41588-025-02374-0) allows completeness in at least one condition. These two filters gave the same count for the original table in the [earlier analysis](tmt-effects.md). They can differ on new data.
2. Check the rounding assumption. `--digits` is a number of significant digits from 1 to 12. Supply a known export precision. Decimal values with more significant digits than specified fail the run. Zeros stay zero and never become small positive measurements. Ineligible rows and unused channels are checked too. See `medians.tsv` for the nominal median and limits for each channel and the separate arithmetic profiles.
3. Inspect `precision.tsv`. It contains the original log2 mean difference, pooled standard error, two-sided P, estimated false discovery rate at that row’s threshold (`q`), sensitivity limits for all four quantities, nominal `selected` and bounds-based `status`. Positive effects favor the first group. Read the selection column separately from q.
4. Read `arithmetic.tsv` to check a different question. All five profiles use the same printed measurements and permutation draws. `DOUBLE` uses binary64 throughout. Each other profile rounds log2 values to binary32. `INPUT_` additionally rounds the input to binary32 and `CENTER32` additionally rounds the median and centered result. Group statistics use binary64. The profiles are sensitivity tests. The historical internal arithmetic is unknown.

| Status | Interpretation and action |
|---|---|
| STABLE_PASS | Selected throughout the modeled rounding range with the fixed panel, seed and draw count. Check biological assumptions separately. |
| STABLE_FAIL | Unselected throughout that range. The calculation succeeded. |
| UNRESOLVED | The conservative bounds do not settle the decision. Obtain unrounded measurements before treating it as stable. A reversal has not been established. |
| SKIP3 | Restore a readable export where permitted or skip the analysis. |
| FAIL2 | Check the decimal grid, range, IDs, flags, channel order and options. Retry in a new directory. |
| NO_RESULT | Check eligibility and zeros. No group passed the complete-panel filter. |

## How the limits are calculated

For a positive printed value x, take its decimal order e and use a symmetric half-unit of 5 × 10^(e − digits). The exponent is determined from the original decimal string. At a power of ten this symmetric assumption can be wider than the rounding cell below the boundary. Trailing zeros do not specify extra precision. This follows the working assumption in the [existing quantification control](maxquant-tmt/verify.py). Compatibility with a decimal grid cannot prove how a file was exported.

Transform both endpoints to log2. Compute the median over all lower endpoints and over all upper endpoints independently for each channel. This allows the middle observations to exchange order. For each reporter subtract the upper median from its lower endpoint and the lower median from its upper endpoint. Arithmetic includes a small outward numerical allowance. These limits are conservative because a reporter can also contribute to its own median.

The pooled test assumes independent triplicates, equal variance, four degrees of freedom and S0 = 0. Squared SE equals the sum of the six within-group pairwise squared gaps divided by 18. When a gap spans zero its minimum magnitude is zero. Bound the absolute mean difference and SE separately, then evaluate the two-sided t tail at the resulting extrema. A possible zero SE gives the full P interval [0,1]. For nominal zero SE the existing [Perseus implementation](perseus.md) assigns P = 1 and the figure statistic is unavailable.

For every observed P interval [L,H], count null upper endpoints at or below L for the lower numerator and null lower endpoints at or below H for the upper numerator. Divide by the draw count. The largest possible denominator counts observed lower endpoints at or below H. The smallest counts observed upper endpoints at or below L and includes the threshold’s own row exactly once. Include ties and cap q at 1. Equivalent two-sided group allocations share interval calculations while retaining their draw multiplicities.

The decision uses the largest observed threshold whose estimated false discovery rate is at most 5%. A row is stable if its own upper q qualifies or its highest P is no greater than a guaranteed qualifying threshold. Conversely it is stably unselected if its lowest P exceeds every possibly qualifying threshold. All other decisions remain unresolved. These bounds address export rounding only. They do not bound biological sampling error, missing measurements, alternate peptide assignments, alternate seeds or software versions.

## P144 checks

The [PXD057390 deposit](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) has 9,280 rows. Of 92,800 corrected intensities, 3,663 were zero and all 89,137 positive values fit a five-significant-digit grid, including 80,384 using all five digits. After flag and peptide filtering 8,815 groups remained. The 8,558 complete groups entered every profile.

| Nominal selection | Stable under rounding | Unresolved | Total |
|---|---:|---:|---:|
| Selected | 53 | 2 | 55 |
| Unselected | 8,488 | 15 | 8,503 |

**RANBP6 (714) and MRPL47 (7687)** are the two nominal selections requiring review. Their per-threshold q intervals are approximately 0.0405–0.0512 and 0.0423–0.0538. All five arithmetic profiles selected the same 55 groups. The [machine-readable report](tmt-precision/RESULTS.json) lists all 17 unresolved groups and the separate BCAT2 control. The seed, centering and S0 reproduce the project’s specified reconstruction.

The verifier freezes the calculated results before comparing against [Figure 3r](tmt-figure.md). It keeps 8,223 unique-name pairs separate from 335 pairs matched using effects. For the latter, agreement on effects is partly a consequence of the matching rule. All plotted effects fall inside the corresponding rounding envelopes. All plotted −log10(P) rounding cells of radius 0.005 intersect their respective envelopes. Separate intersections do not demonstrate joint agreement.

**BCAT2 remains discrepant.** The deposited values give 0.82501742 versus 0.82 in the figure. The modeled interval of 0.821917–0.828125 overlaps the printed cell. BCAT2 remains unselected. The four binary32 profiles yield two or four discrepancies beyond 0.005 compared with one for binary64. No input was tuned to the figure.

## Reproduce the independent check

With Python 3.11+, PowerShell 7 and Java 17+, prepare a fresh folder containing the original `proteinGroups.txt`, `P144.xml` and `P144.xlsx` as described in [the figure guide](tmt-figure.md#reproduce-the-checks). The [input hashes and URLs](../../tools/literature/tmt_figure/study.py) pin the PRIDE member and the PMC article and workbook. The verification command uses no network.

```sh
python -B tools/literature/tmt_precision/verify.py --jar build/cli/omicsmatic-0.4.1.jar --refs refs --out check
```

The [Python control](../../tools/literature/tmt_precision/control.py) uses decimal endpoints, a closed-form t tail and [independently generated .NET draws](perseus/draws.ps1). The [verifier](../../tools/literature/tmt_precision/verify.py) checks every group, all five arithmetic profiles, all six medians, labels, threshold counts and calls. Numerical differences must remain below 10⁻⁹. Nominal and bounding q values and decisions must agree exactly for this fixture.
