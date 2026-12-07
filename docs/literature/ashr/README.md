# Adaptive shrinkage with ashr

Use `ashr fit` to estimate a shared prior from a table of effects and their standard errors. Use `ashr posterior` to apply an existing prior. Both commands run in Java. The `ashr original` adapter runs the pinned R package for original-software comparisons and additional models. `ashr fisher` prepares enrichment log odds ratios and their standard errors from contingency tables. [Native commands](NATIVE.md) · [Original software and Fisher commands](ADAPTER.md)

In the platelet study, Figure S20A pools 12 inherited-disorder comparisons and Figure S20B pools nine cell-type comparisons. Keeping the marker library and the two fit groups aligned with the authors’ scripts reproduces the displayed posterior probabilities and local false-sign rates within the resolution of the figure. [Paper comparison and limitations](PAPERS.md) · [Published paper](https://doi.org/10.1016/j.ajhg.2025.07.003)

**Read `WARNINGS.md` for any excluded observations.** An effect with no measured standard error can receive a prior-based posterior summary. Some optional original component-weight rows have nonunit sums or undefined values. A missing input or unavailable R runtime returns exit 3 with a recovery action. Invalid inputs, failed fits and invalid original outputs return exit 2. Use a new output directory on each run.
