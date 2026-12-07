# Plotting a posterior trace

Pass the exact column name from the trace log. For several runs, supply a manifest with one path per line using `--logs runs.txt`. The plot retains each chain's recorded state coordinates after burn-in. Use the same burn-in setting for its numerical summary.

```sh
java -jar omicsmatic.jar tracer plot --log primates.log --parameter TreeHeight --out tree-height
```

| File | Contents |
| --- | --- |
| `trace.png`, `trace.tsv` | Sampled parameter values in state order, identified by chain. |
| `marginal.png`, `marginal.tsv` | Gaussian density for continuous parameters, observed probability mass for integer or categorical parameters. The table supplies coordinates for reuse. |
| `WARNINGS.md` | Diagnostic details when a chain has no usable bandwidth or an input prevents plotting. |

For continuous parameters, the Java code uses Tracer's normal-rule bandwidth, linearly bins draws onto its 512-point grid, and convolves on a doubled grid. A constant continuous trace has no positive bandwidth. Its history is still exported, and a marginal image requires at least one estimable curve. For categories, the plot aligns names across chains and labels the axis with the original categories. [Java implementation](../../../src/main/java/org/jlinalg/cli/TracerPlot.java)

## Reproducing the plot comparison

The reference comparison uses the released Tracer 1.7.2 plotting classes on three parameters in each of two published primate tutorial logs. It checked all 40,506 retained state/value pairs, 3,072 density ordinates, and 28,579 interior points of the curves drawn by the original GUI. The largest absolute density difference was 2.25 × 10⁻¹⁴. The two points the GUI adds to close each filled polygon are recorded separately. [Numerical comparison](PLOT-COMPARISON.json) · [Official Tracer 1.7.2 release](https://github.com/beast-dev/tracer/releases/tag/v1.7.2)

With the qualified executable and original inputs restored, run the comparison from the repository root with fresh output paths.

```sh
python3 tools/literature/tracer/compare_plots.py \
  --jar omicsmatic.jar --original tracer.jar \
  --short historical_primate-mtDNA.log --long historical_primate-mtDNA_long.log \
  --work plot-comparison-work --report plot-comparison.json
```

The reference manifest identifies the original software and logs by version, size and checksum. [Reference manifest](REFERENCES.json) · [Package identity](BUILD.json)
