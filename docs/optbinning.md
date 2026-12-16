# OptBinning for paired pseudotime trajectories

Use `optbinning pseudotime` to estimate cut points separately for a reference and a query trajectory. All examples assume a JAR built from the source revision containing this command.

```sh
java -jar omicsmatic-0.4.1.jar optbinning pseudotime \
  --reference healthy.tsv --query disease.tsv --points 14 --out binning
```

The input files are tab-separated, optionally gzip compressed. Include a unique `cell` identifier per file and a finite numeric `pseudotime` for every row. Supply at least two cells with different times in each file. The default scales each trajectory independently to [0, 1] by subtracting its minimum and dividing by its range. Use `--scale none` to retain times already in [0, 1]. No registration or reference download is needed for the Java fit.

## Interpretation

[R046](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) used OptBinning to inform the number of interpolation points for a Genes2Genes comparison. The [study notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/7_Trajectory_analysis/Genes2Genes_alignment_analysis_RQ1-v2.ipynb#L1252-L1260) fits numerical `ContinuousOptimalBinning` with each independently scaled Palantir time vector serving as both predictor and target.

**A split count and an interval count differ by one.** The notebook prints 13 and 14 split points. These define 14 and 15 intervals. It then uses 14 interpolation points for one alignment and tries 13 elsewhere. No general rule for selecting a shared count is specified. Inspect the two fits before choosing `--points`.

* `summary.tsv` gives the original range, cell count, split count and interval count for each trajectory.
* `splits.tsv` contains the ordered cut points. `cells.tsv` keeps the input cell order and reports the time used in fitting and zero-based interval. Values equal to a cut enter the interval on the right.
* `intervals.tsv` gives counts and mean time per interval. `--points N` with N ≥ 2 also writes `grid.tsv` with N equally spaced points including 0 and 1. This grid is separate from the adaptive cut points.
* Estimate the pseudotimes upstream and run trajectory alignment separately. This command does not reproduce the underlying participant analysis.

## Method and original runtime

The native fit implements the unweighted, numerical identity-target case of [continuous optimal binning](https://gnpalencia.org/optbinning/binning_continuous.html). Its regression tree scores squared-error improvement using double targets and float32 features. The minimum leaf size is the ceiling of 5% of cells, which also bounds the tree to 20 leaves.

With predictor equal to target, consecutive leaves have increasing means. The [upstream continuous objective](https://github.com/guillermo-navas-palencia/optbinning/blob/e6d6435a8e59bdada37cc441282daa60f7f113bd/optbinning/binning/model_data.py#L330-L350) sums absolute deviations of interval means from the overall mean, scaled to integers. Any merged mean is a convex combination. Its deviation cannot exceed the largest individual deviation, so keeping every leaf attains an optimum for this case. Tree rounding and multiple equally good integer solutions can affect cut choices. Java warns about possible ties. It preserves the first maximum and keeps all leaves. This argument does not extend to external targets, manual constraints, weights or general supervised binning.

To use the original solver, provide `--python` with the full path to an interpreter in a dedicated environment. Where permitted, install `optbinning==1.1.0` with its dependencies using that interpreter's `-m pip install` command. The adapter fits the two series independently and requires `OPTIMAL` on both. The original paper does not specify the OptBinning version. The linked notebook reports Python 3.8.18. The tested provider is a modern comparison version. Its default timeout is 300 seconds and can be changed with `--timeout SECONDS`.

**Check `analysis-status.json` and any `WARNINGS.md` before use.** No splits means a single interval. Review cohort size and time resolution. If a tie warning appears, compare the provider result before choosing a shared grid. For a successful run with original provider messages, inspect `provider.log`. Exit **SKIP3** requires restoring a missing input or installing the provider where allowed. Exit **FAIL2** requires correcting invalid fields, scale, options or an execution problem. Retry in a fresh directory. Neither failure path publishes partial trajectory tables.

See the [independent comparisons](literature/optbinning/README.md) and [verification script](literature/optbinning/verify.py).
