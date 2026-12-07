# Using the native Tracer summary

Use `tracer summarize` to inspect a sampled parameter, its uncertainty and the serial dependence of its retained draws. Start with a separate summary for each chain. For a study using a strict ESS threshold of 200, the following command also writes a per-parameter threshold check.

```sh
java -jar omicsmatic.jar tracer summarize \
  --log primate-mtDNA.log --ess-threshold 200 --out primate-diagnostics
```

Accept a plain or gzip-compressed, tab-separated log with one state column followed by named scalar traces. Integer, real and categorical traces can share one file. Leading `#` or `[` comment lines and trailing BEAST logger tabs are supported. Compressed and uncompressed inputs are both opened read-only. The manifest records each input's SHA-256 and the program checks the identities again before publishing the results into a new directory.

### Burn-in and independent chains

The default burn-in is the final state divided by ten, rounded down. The number of rows removed is that value divided by the sampling interval, rounded down again. With a sampling interval of 1,000, an explicit burn-in of 1,999 removes one record. `chains.tsv` gives the actual retained first and last states. State numbers use the source convention that maps an initial MrBayes state of 1 to 0. Provide an explicit `--burnin-states` when a late-starting run or a restarted analysis makes the automatic fraction unsuitable.

A `--logs` manifest contains one file path per line. Relative paths resolve from the manifest's directory. An optional `--parameters` file lists exact column names, one per line. For example, put `replicate-1.log` and `replicate-2.log` on separate lines of `runs.txt`.

```sh
java -jar omicsmatic.jar tracer summarize \
  --logs runs.txt --parameters parameters.txt --burnin-states 100000 \
  --combine true --ess-threshold 200 --out replicate-diagnostics
```

The program computes each file's burn-in independently and emits `chain1`, `chain2` and subsequent chains in manifest order. The combined estimate concatenates the retained values in that order, as in Tracer's `CombinedTraces`. ACT and ESS are recalculated on the concatenated series. Check marginal distributions, state histories and individual ESS values before interpreting the pooled estimate. The order of independent files can influence the autocorrelation at their join.

Combining requires the same ordered parameter names, types and step size. Without an explicit `--combine` setting, incompatible inputs yield per-chain results and a warning. `--combine false` requests per-chain analysis only. `--combine true` fails on incompatible axes. The same file or hardlink listed twice fails. Separate files with identical bytes produce a warning and preserve the upstream pooled draw count. Check the provenance and seeds of such files.

### Reading the tables

| Product | Interpretation |
| --- | --- |
| `chains.tsv` | Input identities, sample counts, burn-in in state units, number of removed rows, spacing and actual retained state range. |
| `summary.tsv` | One row per requested parameter and chain, plus available pooled rows. `n` includes every retained draw. `sd` and `variance` describe posterior dispersion. `stderr_mean` estimates uncertainty in the Monte Carlo mean from serially correlated draws. `act` is in chain-state units and `ess` is an effective number of samples. |
| `frequencies.tsv` | Original labels and frequencies for categorical and integer traces. Tied modes use the lowest original code. Categories are coded in order of first appearance. Nominal 95% credible sets accumulate probability in descending frequency order, with ties in code order. |
| `ess-check.tsv` | Written when `--ess-threshold` is set. `strictly_greater` compares a finite ESS with the supplied threshold. Equality yields `false`. Unavailable ESS yields `NA`. |
| `analysis-status.json`, `manifest.yaml`, `WARNINGS.md` | Typed run status, source identity and options, and diagnostic warnings when present. |

For finite, varying numerical traces, the central interval uses empirical 2.5% and 97.5% order statistics. The median and quartiles use the same nearest-rank convention. The 95% and 50% HPD intervals use the shortest sorted window of `round(probability × n)` draws, choosing the first window at a tied width. The geometric mean requires all retained values to be positive. The correlation calculation sums positive pairs of adjacent sample autocovariances and examines lags below `min(n − 1, 2000)`. [Statistical source manifest](NATIVE-REFERENCES.json)

### Warnings and failures

- A constant numerical parameter retains its mean, range and zero dispersion. ACT, ESS and uninitialized order-statistic fields are marked `NA`. Tracer 1.7.0's raw getters can return ACT 0 and ESS 1 for a constant. Releases 1.7.1 and 1.7.2 report undefined ACT and ESS. A threshold decision for that parameter is unavailable.
- A retained numeric `NaN` or infinity yields `status=nonfinite-input`, preserves the sample count and withholds the parameter's numerical estimates. Other parameters still receive their own results. An integer type inferred from lexical input may contain numbers outside the 32-bit integer range or fractional values printed without a decimal point. The discrete counts follow Tracer's integer conversion and the program reports when it changes a value. Numerical summaries use the original doubles.
- When retained draws number fewer than five, the table gives the available numerical results and warns that Tracer's graphical estimates view hides most of those fields. Inspect longer runs before drawing biological conclusions. An arithmetic overflow yields `status=numerical-overflow` and affected fields are marked `NA`.
- Different category codebooks can assign the same internal integer to different labels in two files. The program preserves all per-file frequencies and omits that parameter's combined categorical row with a warning. Other compatible parameters still have pooled estimates.
- Missing inputs return exit 3 with recovery guidance. Invalid spacing, malformed rows, an excessive burn-in, repeated input paths or an incompatible explicitly requested combination return exit 2. Failed analyses publish diagnostic records only. An existing output directory is preserved. Supply a new output directory for a retry.

A high ESS measures precision under the sampled process. Inspect trace histories and agreement between independent runs to assess stationarity and mixing for the parameters relevant to a study. The qualification includes historical public primate traces and anonymous edge controls. [Original Tracer comparisons](ORIGINAL.md) · [Packaged diagnostic checks](NATIVE-DIAGNOSTICS.json)
