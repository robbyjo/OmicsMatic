# Native nearest-neighbour propensity matching

`matchit nearest` matches binary-treated units to controls without replacement. Each unit needs a unique ID, a treatment value of 0 or 1 and complete numeric covariates. The output keeps the input order and the source IDs. Use the actual input order when reproducing a previous match, particularly when many controls have the same covariates.

```sh
omicsmatic matchit nearest --data exons.tsv --id id --treatment chrY \
    --covariates GC,length --ratio 100 --discard control \
    --calipers GC=0.01,length=5 --out exon-matching
```

P216 rounded exon GC fractions to two decimals before fitting this model. Supply those prepared values to reproduce the matching step. The named caliper widths in that call use standard deviations. The paper's code uses 100 as the maximum number of autosomal controls per selected Y exon. [Study matching code](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/2_match_autosomal_exons.R)

## Matching settings

The native implementation fits a binomial GLM with an intercept and logit link to all units, using each numeric covariate as an additive term. The deterministic Java CPU solver performs weighted least squares for each IRLS update. Initialization and the relative deviance stopping criterion follow R's default binomial fit. The package records coefficients and iterations. Rank-deficient designs, nonfinite values, a missing treatment group, or nonconvergence produce an input or fit error.

- `--ratio` is the fixed maximum number of controls per treated unit, with a default of 1.
- `--discard control` excludes control scores outside the inclusive range of treated scores. Other available choices are `treated`, `both` and the default `none`. The scores are fitted once before discarding.
- `--calipers GC=0.01,length=5` limits the absolute difference on each named fitted covariate. By default, the width multiplies the covariate's sample standard deviation over all units still eligible after common-support discarding. Set `--std-caliper false` to supply absolute widths. The boundary is inclusive.
- `--order largest` visits higher-propensity treated units first. The `smallest` and `data` choices visit ascending scores or input order. All eligible treated units get one turn per round before the next round begins. Competing units cannot reuse a control.

MatchIt 4.7.2 orders the full input stably by propensity, then searches outward from each focal unit and its earlier matches for eligible controls. Equally scoring controls on the left of a focal row are encountered in reverse score-index order. On the right they are encountered in forward order. With one treated unit and a ratio greater than one, upstream bulk selection can order tied controls differently. The native command warns in this setting. Floating-point changes in near-tied distances can change an individual control ID. The public study comparisons include the exact match slot, ID and subclass. [Upstream nearest matching code](https://github.com/cran/MatchIt/blob/4.7.2/src/nn_matchC_vec.cpp) · [Upstream distance search](https://github.com/cran/MatchIt/blob/4.7.2/src/internal.cpp)

## Outputs and warnings

`units.tsv` gives the ID, treatment, fitted probability, common-support discard flag, matched subclass and normalized ATT weight for every unit. Unmatched units have subclass `NA` and weight zero. Every matched treated unit has weight one. Before normalization each matched control has weight one divided by the number of controls in its subclass. Control weights are then scaled to mean one across matched controls.

`pairs.tsv` gives each treated ID, matched control ID, round and subclass. Rows are grouped by treated input order. A smaller set than the requested ratio can result from calipers, ordering, common-support trimming or limited controls. Inspect `WARNINGS.md`, `units.tsv` and subclass sizes before using the selected units. A missing data file produces SKIP3 with the requested input action. Malformed input, a failed propensity model and zero matched pairs produce FAIL2. Repeat corrected analyses in a new output directory. [MatchIt weights and methods](https://kosukeimai.github.io/MatchIt/reference/matchit.html)
