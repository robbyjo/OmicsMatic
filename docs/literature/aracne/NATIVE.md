# Native ARACNe adaptive-partition inference

**Use the upstream adapter for release-specific network reconstruction.** Identical expression input and the same calibrated cutoff of 0.7573920403957021 nats gave 384 native candidates and 869 candidates from the April 2016 ARACNe-AP executable on the 6,249-gene human B-cell panel. Only 94 edges appeared in both outputs. The published-method native calculation reproduced analytical controls. Its scores and edge sets differ materially on general expression data. `infer-original` and `network-original` run the 2016 release under your own academic license. The standalone `dpi` operation accepts the original release’s unpruned scores. [Original runtime and comparisons](ORIGINAL.md)

The project provides two operations for human expression data. `infer` builds one candidate network from expression and a list of measured regulators. `dpi` applies the data processing inequality (DPI) to a supplied network of mutual-information (MI) edges. Both operations use natural logarithms, so MI is measured in nats. The expression-to-network calculation follows the published adaptive-partition method. [Lachmann et al.](https://doi.org/10.1093/bioinformatics/btw216) · [Liang and Wang, Algorithm 1](https://doi.org/10.1155/2008/253894)

```sh
java -jar omicsmatic-0.4.1.jar aracne-ap infer \
  --expression expression.tsv --regulators regulators.txt \
  --mi-threshold 0.10 --out inferred-run

java -jar omicsmatic-0.4.1.jar aracne-ap dpi \
  --edges candidate-edges.tsv --out pruned-run
```

The example uses an illustrative absolute cutoff of 0.10 nats. A study p-value such as 10⁻⁸ requires calibration at the appropriate sample size before use as an MI cutoff. The original-runtime operations are `infer-original` and `network-original`. Use `--help` on the corresponding command for its threshold, resampling and consolidation options.

On 242 epithelial pancreatic expression profiles, the original calibrated cutoff produced eight edges and the native MI estimator produced zero. With a supplied cutoff of 0.04 nats, the original release yielded 1,722 candidate edges. Applying native DPI to those exact candidates reproduced all 1,706 retained edges and their original directed MI values. The same operation reproduced all 868 retained B-cell edges from 869 candidates. [Pancreatic comparison](PAPERS.md) · [B-cell comparison](ORIGINAL.md)

## Inputs and outputs

The expression TSV header begins with `gene`, followed by unique sample IDs. Each gene occupies one row with finite measurements. The regulator file lists one unique measured gene per line without a header. The analyses preserve gene identifiers as supplied. Select `--no-dpi` on `infer` to save the thresholded candidates for inspection or use as input to `dpi`.

The edge input and the output `network.tsv` have three tab-separated columns, `Regulator`, `Target` and `MI`. The output sorts the directed regulator–target labels lexicographically. MI is symmetric. A regulator role supplies the output orientation. When both genes are regulators, the inference can report both orientations. Establishing a causal direction or a signed regulatory effect requires additional evidence.

## Numerical conventions

1. Rank each gene across all samples in decreasing expression order. Rank 1 is the highest expression. The native inference requires distinct expression values within each gene.
2. Start from the complete rank rectangle. Split both axes at their mean observed rank inside the current rectangle. Ranks equal to the split go into the lower rank interval. Always keep the first split. For each subsequent rectangle with at least three observations, compare the four quadrant counts with one quarter of the rectangle's total using Pearson's chi-square statistic. Subdivide when the statistic is at least 7.815.
3. For each nonempty terminal rectangle with `k` of `n` observations and marginal rank widths `u` and `v`, add `(k/n) log(k n / (u v))`. Evaluate every regulator against the other expression genes and retain scores strictly greater than the supplied absolute cutoff.
4. For DPI, a regulator pair must already be connected. For each target they share, mark a regulator-to-target arm if its score is strictly smaller than both the other arm and the regulator-to-regulator score. Simultaneously remove all marked arms. At zero tolerance, equal weakest scores survive. An unmeasured arm cannot support a pruning decision. [ARACNe method](https://doi.org/10.1186/1471-2105-7-S1-S7) · [TF–TF–target pruning](https://pmc.ncbi.nlm.nih.gov/articles/PMC5615246/)

The run manifest records input hashes, cutoff, counts, DPI settings and retained edges. Successful runs that return no edges include a warning. Check the cutoff, sample panel, expression IDs and regulator list.

## Warnings and required actions

- **SKIP3** means an input file or original runtime is missing. The run directory contains `WARNINGS.md` with the missing prerequisite and setup action.
- **FAIL2** means the input or options failed validation. For tied expression, use a documented tie-free panel and record all exclusions, or run the original software with an explicit seed. Keep all nonfinite or tied genes and the reasons for exclusion in your input preparation record.
- The reciprocal consistency check permits the larger of 10⁻¹⁴ nats and 16 units in the last place of the larger score, because floating-point summation can vary with direction. This tolerance applies only to checking reciprocal inputs. The DPI comparisons use a strict inequality with zero tolerance. Each directed score is retained and used for comparisons in its own direction. For larger discrepancies, check both estimates for the regulator pair. Use a new output directory for every retry.
