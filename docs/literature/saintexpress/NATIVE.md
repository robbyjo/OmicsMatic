# Native SAINTexpress spectral-count scoring

`saintexpress score` fits the ordinary release 3.6.1 control-based spectral-count model in Java. Each output row represents an observed test bait–prey pair. For the original executable, including prey–prey topology evidence, use `saintexpress score-original`. The model and its use of controls are described by Teo and colleagues. [SAINTexpress methods](https://doi.org/10.1016/j.jprot.2013.10.023)

```sh
java -jar omicsmatic.jar saintexpress score \
  --interactions inter.dat --prey prey.dat --bait bait.dat \
  --ncontrols 100 --ncounts 100 --out result
```

Supply three headerless tab-separated text files. A run ID identifies a single test or control purification. Give each run a unique ID, repeat the bait label for its replicate runs, and declare at least one test and one control.

| File | Columns | Example |
|---|---|---|
| Interaction counts | run ID, bait label, prey ID, nonnegative integer count | `runA1   A   P12   7` |
| Prey | ID, protein length, gene symbol | `P12   516   EXAMPLE` |
| Bait | run ID, bait label, T or C | `runA1   A   T` |

The input examples above show the fields with spaces for readability. Use tabs in files. The prey reader also accepts a lone ID or two columns. With two columns, a numeric second field supplies length and the prey ID supplies the symbol. A nonnumeric second field supplies the gene symbol. A one-column record has an empty gene symbol. The symbol determines self interactions. When it equals a test bait label, that bait's replicate counts for the prey are set to zero. The interaction row remains in the output. Unlisted replicate counts are zero. The final record for a repeated run–prey measurement supplies its value, and a warning counts repeated cells.

## Counts, probabilities and thresholds

The fitted background is specific to each prey. The largest `--ncontrols` measurements supply the control mean (floor 0.1) and sample variance. The null generalized-Poisson dispersion is 0.1 unless the variance exceeds that mean. In that case it is `1 − sqrt(mean / variance)`. The enriched mean is five times the control mean and its dispersion is 0.1. The historical likelihood clamps counts to the component means before converting them to integers. The reported replicate probability is zero for counts of one or less or counts at or below the truncated mean across **all** control runs.

Iterated conditional modes update the latent replicate indicators and a single bounded log prior odds. Each observed nonzero bait–prey group contributes unit total weight, distributed equally among its replicates. The source and native scorer sum squared deviations from the smallest retained control count to the largest. This matters at the variance-equals-mean boundary. The native scalar implementation uses the release's trust-region updates, log-odds bounds of −15 and 15, objective tolerance of 0.0001 and limit of 100 function evaluations per update. Stable log arithmetic preserves long products that can underflow in the original. The outer iteration stops at a relative likelihood change below 0.001 or after 15 rounds. Check the fitted prior, iterations and convergence in `manifest.yaml`.

`--ncounts` selects the highest replicate probabilities for the reported AvgP. Both count limits default to 100 and use at most the available replicates or controls. In release 3.6.1 the supplied `--frequency` proportion (default 0.5) enters a flag whose downstream scoring branch is inactive. Changing it has no scoring effect.

* `list.txt` preserves the 17 source columns, two-decimal display and first-observed bait–prey order. With no network, SaintScore and TopoAvgP equal AvgP and TopoMaxP equals MaxP. The `boosted_by` field is empty.
* `scores.tsv` retains the unrounded AvgP, MaxP, SaintScore, minimum replicate log odds, fold change and BFDR. Fold change divides the mean of all test replicates by the fitted control mean. At machine extremes the original likelihood ratio can yield signed infinite log odds. The native output preserves the sign and counts those cases in `WARNINGS.md`.
* For BFDR, take the average of `1 − p` over all scores **strictly greater** than the current unrounded AvgP. All members of a tie receive the same BFDR, and tied maxima receive zero. Ranking rounded scores can change the result. A direct comparison to a manuscript table that filters the displayed two-decimal BFDR should use `list.txt` and the paper's stated inequality. `scores.tsv` supports a separate full-precision cutoff.

The command checks referenced runs, prey IDs, count integrality, positive limits, valid test/control labels and frequency bounds before emitting scientific results. Counts and per-prey control or per-bait test sums must fit the historical unsigned 16-bit accumulator. Baits with more than 255 test replicates exceed the release's replicate counter. Invalid inputs return exit code 2. An empty set of observed test interactions produces header-only output and a warning.

## Numerical verification

The release control uses the authors' complete TIP49 example, direct execution of the distributed Linux 3.6.1 binary, control truncation and replicate truncation, deliberately tied scores, a self interaction, zero counts and two frequency settings. A separate Python oracle evaluates the generalized-Poisson likelihood, posterior, fold change and all strictly-higher-score sets. The qualification records original and native discrepancies by field at the displayed precision and counts classification changes at both reported BFDR inequalities. Reproduce the comparisons using the original distribution and the packaged JAR. [Native comparison](NATIVE-QUALIFICATION.json) · [Independent verifier](../../../tools/literature/saintexpress/native_qualify.py) · [Original source and runtime references](ORIGINAL-REFERENCES.json)

The four final native files were byte-identical to the 3.6.1 outputs across 11,066 rows. The default TIP49 fit reported 1,666 of 5,521 pairs at displayed BFDR ≤0.05. Selecting the best test replicate and the three largest controls per prey gave 2,143 of 5,521. The maximum independent full-precision differences were 6.67 × 10⁻¹⁶ for AvgP and MaxP, 9.10 × 10⁻¹³ for log odds and 3.90 × 10⁻¹⁴ for BFDR. The native output preserved all 33 signed infinite log odds in the latter control. [Native qualification](NATIVE-QUALIFICATION.json)

The Java implementation and the scalar optimizer attribution are included in the distribution. [Method attribution](../../../src/main/resources/org/jlinalg/cli/saintexpress/ALGORITHM-NOTICE.txt) · [Optimizer notice](../../../src/main/resources/org/jlinalg/cli/saintexpress/COBYLA-NOTICE.txt)
