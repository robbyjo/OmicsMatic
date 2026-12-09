# Independent check of the MosCoverY match

The authors released the candidate exon table and their fitted MatchIt object. Together they permit a direct check of the propensities, eligible controls, allocation rounds and matching weights for the xGen analysis. The observations are human genomic intervals. The binary indicator identifies a Y exon (1) or an autosomal candidate control (0). [Paper](https://doi.org/10.1016/j.ajhg.2025.08.016) · [Authors’ archived software](https://doi.org/10.5281/zenodo.14205915)

## What was checked

The independent implementation fits a binomial logistic model with an intercept, rounded GC fraction and exon length. It centers and scales both predictors for numerical stability, solves the likelihood score equations, and converts the coefficients to the original units. A second fit independently reproduces the binomial iteratively reweighted least-squares stopping rule used by R. The audit retains both sets of probabilities. Controls outside the range of Y-exon propensities are discarded. Standardized calipers use the sample standard deviations of GC and length among the remaining candidates and Y exons.

For each of 100 rounds, Y exons are considered in descending propensity order. The verifier enumerates every unused control within both calipers and compares the reported choice to the smallest available absolute propensity difference. A slot may be empty only when the exon has no eligible control left. An eligible tie can support multiple valid selections. A separate comparison to the authors’ match matrix checks the exact control identities.

The verifier calculates the expected weights from the matched subclasses. Each matched Y exon gets weight 1. Each selected control gets a weight proportional to the reciprocal of the number of controls in its subclass, rescaled so that nonzero control weights average 1. Unselected exons have weight 0. Covariate balance uses the same weights and standardizes each mean difference by the original Y-exon sample standard deviation. [MatchIt nearest-neighbour documentation](https://kosukeimai.github.io/MatchIt/reference/method_nearest.html)

## Results for the authors’ fitted object

All 46,169 propensities agreed with the independently fitted model within an absolute difference of 7.76 × 10⁻¹⁵. Of the 45,985 candidate autosomal exons, 6,514 fell outside common support. Each of the 18,114 assigned controls was the closest eligible choice at the time of allocation. At 14,173 slots, more than one control attained the minimum within an absolute propensity tolerance of 10⁻¹².

Among 184 Y exons, 179 received 100 controls. The other five received 85, 43, 43, 42 and one control, leaving 286 slots unfilled. The independent weights agreed with the archived fit within 1.17 × 10⁻¹¹.

| Covariate | Standardized mean difference before matching | After matching with subclass weights | Largest observed pair difference | Effective caliper |
| --- | ---: | ---: | ---: | ---: |
| GC fraction | −0.861 | <0.000001 in magnitude | 0 at the reported two-decimal precision | 0.000831 |
| Exon length | −0.162 | +0.0943 | 1,191 bp | 1,203.4 bp |

The standardized length caliper of 5 corresponds to more than a thousand bases in this candidate set. After weighting, Y exons averaged 163.90 bp and their selected controls averaged 149.19 bp. Matching removed the measured GC difference while leaving a mean length difference of 14.71 bp. These figures describe the archived fitted object. The study report compares that object with the distributed normalization panels. [Study report](PAPERS.md)

## Sensitivity to the copy-number count cutoff

The paper describes candidates with fewer than 10 gains and losses. The released R code accepts counts equal to 10. We applied both rules to the same uniquely identified intervals in the authors’ 204,829-row count table, retained the original order, and refitted with the same options in MatchIt 4.7.2. Of the 4,836 controls at the boundary, 2,968 had only gain count 10, 1,852 had only loss count 10, and 16 had both.

| Measure | Released rule (≤10) | Strict rule (<10) |
| --- | ---: | ---: |
| Candidate autosomal controls | 45,985 | 41,149 |
| Controls discarded outside Y-exon propensity support | 6,514 | 5,650 |
| Assigned controls | 18,114 | 18,012 |
| Y exons with all 100 controls | 179 | 168 |
| Empty matching slots | 286 | 388 |

The two fits shared 16,274 selected controls. Of these, 12,894 kept the same Y-exon assignment and 1,580 kept the same allocation round as well. All 1,840 controls removed from the inclusive selection were ineligible under the strict rule. The strict fit selected 1,738 additional controls. The threshold therefore affects the normalization panel even though all 184 Y exons still received a match.

R’s default stopping rule ended the strict logistic fit after eight iterations. Its probabilities agreed with the independent eight-iteration fit within 2.38 × 10⁻¹⁵. Continuing to the numerical maximum likelihood estimate changed at least one probability by 1.43 × 10⁻⁸. The saved comparisons retain this difference and use the source stopping rule for the nearest-control audit.

## Reproduction

After restoring the public exon sources and projecting the fitted object as described in the study report, run the following command with NumPy and SciPy installed.

```sh
python3 tools/literature/matchit/exon_neighbours.py --source authors \
    --data inputs/exons.tsv --units inputs/historical-units.tsv \
    --pairs inputs/historical-pairs.tsv --out historical-audit.json
```

To check a new OmicsMatic run, supply its `units.tsv` and `pairs.tsv` with its exact input table, and use `--source native` or `--source original`. The output records the input hashes, numerical agreement, ties, missing slots, effective calipers and balance before and after matching. [Comparison records](NEIGHBOURS-COMPARISON.json)

The complete packaged validation uses both commands on both candidate populations. Supply the authors’ copy-number counts and the checked executable. Run in a fresh working directory.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B tools/literature/matchit/qualify_neighbours.py \
    --data inputs/exons.tsv --units inputs/historical-units.tsv --pairs inputs/historical-pairs.tsv \
    --counts xgen_plus_spikein.GRCh38.mcas.count.bed --jar omicsmatic-0.4.1.jar \
    --stage matching-validation --out matching-comparison.json
```
