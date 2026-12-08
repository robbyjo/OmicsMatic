# metilene methylation analysis

OmicsMatic supports seven metilene operations for differential methylation in two sample groups. The KDM2A paper used metilene on targeted enzymatic methylation sequencing of blood to discover regions with differential CpG methylation. Its supplement provides 598 selected regions. [KDM2A study analysis and evidence](PAPERS.md)

| Command after `metilene` | What it does | Requirements |
|---|---|---|
| `prepare` | Combine sample bedGraphs into a matrix with one-based CpG positions. | Java and a sample manifest |
| `filter` | Filter original calls by q-value, effect, CpG count and interval length, including the paper’s two selection stages. | Java and the original ten-column call table |
| `region-stats` | Compute the two-dimensional KS test, Mann–Whitney test and group means in supplied BED intervals. | Java and sample fractions |
| `cpg-stats` | Test individual CpGs and correct for multiple testing. | Java and sample fractions |
| `original-discover` | Run de novo segmentation and statistical testing. | An installed metilene executable |
| `original-regions` | Run the original predefined-region analysis, including its missing-value handling. | An installed metilene executable and a BED file |
| `original-cpg` | Run the original single-CpG analysis. | An installed metilene executable |

Run `java -jar omicsmatic.jar metilene --help` to see arguments. Set `--group-a` and `--group-b` to the respective sample header prefixes. Give each run a new output directory. [Matrix and filtering guide](NATIVE.md) · [Native statistics guide](NATIVE-STATS.md) · [Original executable setup and recovery](ORIGINAL.md)

**De novo results depend on the executable.** On the same 24,000 public colorectal CpGs, two builds labeled 0.2-8 reported 314 and 185 regions. Record the executable hash when reporting a result. If the executable is unavailable, the original command skips the analysis and explains how to configure it. [Build comparisons and warnings](ORIGINAL.md)

**Check interval coverage before interpreting significance.** On independent blood specimens, one of the 598 paper intervals contained zero measured CpGs at the selected depth. The original release assigned it one. The adapter preserves source output in `original.tsv`, flags unreportable rows in `region-eligibility.tsv`, and writes eligible rows to `results.tsv`. Upstream adjusted p-values retain the original test denominator. The native command adjusts across covered intervals. Passing the same 597 covered intervals to both commands yielded matching raw and adjusted results. [Sparse-input audit](NATIVE-STATS.md)

**Study scope.** All 598 released KDM2A rows were checked. The original case/control sequencing data and historical metilene command were unavailable. The independent validation uses matched B-cell and monocyte specimens from three healthy donors and separate human tumor/normal methylation data. [Paper and data sources](PAPERS.md) · [Focused local validation](BUILD.json)
