# Summarize Bayesian posterior trees

Use `treeannotator summarize` to select the maximum clade credibility (MCC) tree from a local posterior and inspect its clade supports and node heights. Use `summarize-original` to run the release-matched BEAST2 TreeAnnotator implementation, including its branch-trait annotations and user-supplied target tree. Both commands accept a new output directory. [Native statistics](NATIVE.md) · [Original runtime and restoration](ORIGINAL.md) · [Study evidence](PAPERS.md)

```sh
java -jar "$JAR" treeannotator summarize \
  --trees posterior.trees --burnin-percent 10 --heights ca --out native-summary

java -jar "$JAR" treeannotator summarize-original \
  --release 2.6.7 --beast-jar "$BEAST_JAR_267" --trees posterior.trees \
  --burnin-percent 10 --heights ca --out original-summary
```

The example discards the first 10% of logged trees. Match this setting to the actual analysis. The CLI defaults to 0% burn-in, common-ancestor heights and, for the original command, release 2.6.7. TreeAnnotator summarizes previously sampled trees. To run a new Bayesian analysis, prepare and run the appropriate BEAST model separately.

### Inputs and height choices

- The native command reads ordinary rooted, bifurcating trees from Newick or a NEXUS trees block, including a NEXUS `TRANSLATE` table or gzip-compressed input. All retained trees must contain the same taxa. It scores each sampled topology by the sum of log clade supports and selects the earliest maximizer in a tie.
- `--heights keep` retains the heights on the selected target. `mean` and `median` use samples in which each clade occurs. `ca` uses the height of the most recent common ancestor of the target clade’s taxa in every retained tree. Original BEAST2 **2.6.0** interprets the `keep` option as common-ancestor heights. For literal target heights use native `keep` or original release 2.6.7.
- The original command accepts `--release 2.6.0|2.6.7`. Supply the official release JAR with `--beast-jar` or `TREEANNOTATOR_BEAST_JAR`. It can summarize traits or annotate a separate `--target-tree` using `--posterior-limit`, `--force-discrete`, `--hpd2d` and other release options described by `treeannotator --help`. Use the original route for sampled-ancestor data and check its restrictions for the chosen height mode. [Official BEAST2 sources](https://github.com/CompEvol/beast2)

| Output | Interpretation |
| --- | --- |
| `target.nwk` | Native MCC topology with branch lengths from the selected height rule. |
| `tree-scores.tsv` | MCC log score for every retained tree, with original and retained tree indices. |
| `clades.tsv` | Clade members, occurrences, support and conditional height summaries, including the 95% highest posterior density interval. |
| `target-nodes.tsv` | The chosen sample height, output height and supporting draws per target node. Common-ancestor statistics are also included in `ca` mode. |
| `annotated.tree`, `runtime.log` | The original command’s annotated NEXUS output and release log. |
| `analysis-status.json`, `manifest.yaml`, `WARNINGS.md` when applicable | Exit state, input/runtime checksums, operation provenance and actionable diagnostics. |

**SKIP3** means a required input or original runtime is unavailable. Restore the input named in the warning. **FAIL2** means the input, requested option or source run failed validation. Check the stated cause and the original log, then retry in a new output directory. The native command reports if a chosen summary produces negative branch lengths and preserves those lengths for inspection.

### Comparing releases

With nonzero burn-in, the original 2.6.0 common-ancestor height annotations include zero-filled slots for discarded trees. The branch lengths in its MCC output use only the retained draws. Release 2.6.7 and the native command use the retained trees for both. Check the release when interpreting a mean or 95% interval printed in the original tree. [Version-specific native comparison](NATIVE.md)

### What the comparisons establish

Independent software controls compare the original releases with the packaged adapter and the native summary with original clade and height results. The separate Püschel et al. hominin benchmark uses four published posterior samples. These independent examples do not add paper observations to the 250-paper catalog. [Original verification](ORIGINAL-COMPARISON.json) · [Native verification](NATIVE-COMPARISON.json) · [Hominin benchmark](HOMININ-COMPARISON.json)

For P041, the quantitative comparison measures four marked clade ages independently in the published PDF and JPEG. The human mitochondrial posterior is unavailable in the reviewed public materials. P002 contributes a published-method observation only. [Study scope and measurements](PAPERS.md)
