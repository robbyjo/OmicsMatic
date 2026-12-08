# Measuring SpaGE accuracy on held-out spatial genes

`spage evaluate` computes the statistic used in the original SpaGE comparison. For each gene it ranks the measured and predicted expression across spatial cells, gives tied values their average rank, and correlates the two sets of ranks. A coefficient of 1 is perfect agreement in order. This statistic does not measure absolute expression error. [Original evaluation code](https://github.com/tabdelaal/SpaGE/blob/edd0fb7086eca791c6589020893eb4f034b195c7/benchmark/Performance_evaluation_osmFISH.py) · [Method paper](https://doi.org/10.1093/nar/gkaa740)

```sh
java -jar omicsmatic.jar spage evaluate \
  --measured spatial.tsv.gz --predictions heldout/predictions.tsv --out accuracy
```

Use tab-separated matrices with unique spatial cells in rows and genes in columns. The first field contains the cell ID. The command matches cells and genes by exact identifiers, so reordering either matrix is safe. Both matrices must contain the same cells. Each predicted gene needs measured values. Measured matrices can contain additional genes. When importing published Python predictions with reset integer row indices, recover the original spatial cell IDs from the verified input row order before comparing.

`gene-accuracy.tsv` retains each predicted gene, its cell and complete-pair counts, Spearman correlation and status. A missing expression value propagates to the whole gene's coefficient, as in the authors' SciPy call. Constant profiles and one-cell inputs yield undefined correlations. `summary.tsv` gives both the median among defined genes and the median across all tested genes. The latter is undefined if any coefficient is undefined. Both input digests are recorded in the manifest.

## Six original method-paper benchmarks

The final methods paper evaluated six pairings of four spatial assays and four RNA references. Its README describes the five-pair preprint benchmark. The added pairing used seqFISH+ cortex with the Allen visual cortex reference. All six spatial and reference inputs are available together in the original release. [Published Table 1 and results](REVIEW-PUBLISHED.json) · [Original deposited data](https://doi.org/10.5281/zenodo.3967291) · [Source benchmark directory](https://github.com/tabdelaal/SpaGE/tree/edd0fb7086eca791c6589020893eb4f034b195c7/benchmark)

| Spatial assay | RNA reference | Spatial / RNA cells evaluated | Held-out genes | Source replay median | Paper median |
|---|---|---:|---:|---:|---:|
| osmFISH cortex | Zeisel | 3,405 / 1,691 | 33 | 0.203202 | 0.203 |
| osmFISH cortex | Allen SSp | 3,405 / 5,577 | 33 | 0.199273 | 0.199 |
| osmFISH cortex | Allen VISp | 3,405 / 14,249 | 33 | 0.203027 | 0.203 |
| STARmap | Allen VISp | 512 / 768 | 17 | 0.077326 | 0.125 |
| MERFISH | Moffit | 512 / 768 | 17 | 0.289795 | 0.275 |
| seqFISH+ | Allen VISp | 512 / 768 | 17 | 0.130455 | 0.154 |

The three osmFISH runs used the full paper sample counts, all 33 genes, the published normalization and 30 principal vectors. All three medians matched their published values at the reported precision. For STARmap, MERFISH and seqFISH+, the benchmark systematically selected 512 spatial cells, 768 RNA cells and 17 test genes before inspecting predictions, then ran with 50 principal vectors. The seqFISH+ input also used a systematic panel of 220 candidate spatial genes. These three medians describe the selected panels. The last column describes the broader published experiments. Every held-out gene was removed from the spatial alignment and its expression was supplied only by the reference. [Matrix preparation](../../../tools/literature/spage/review_matrices.py) · [Original replay](../../../tools/literature/spage/review_original.py)

Across six main runs and six smaller controls, the packaged evaluator agreed with SciPy 1.8.1 on all 180 held-out gene correlations, covering 369,657 gene–cell observations. The maximum absolute correlation error was 1.41 × 10⁻¹⁴. The controls used 215 spatial and 320 RNA cells per pair, five prespecified held-out genes and the original deterministic full-SVD branch. On these controls the native leave-one-gene-out operation also matched all 6,450 original expression predictions within 3.56 × 10⁻¹⁵. Ranking these native predictions agreed with the original gene correlations within 5.56 × 10⁻¹⁶. All predictions were finite. The original also reported rounding warnings while calculating display angles from the inverse cosine. Prediction uses the cosine values directly. [Numerical comparison](REVIEW-COMPARISON.json) · [Packaged verifier](../../../tools/literature/spage/review_compare.py)

The corrected release reproduced all 180 per-gene correlations. Forty-eight of 54 output tables were byte-identical across the two tested JARs. Six alignment tables acquired two solver columns and every previously reported field matched. [Final release replay](REVIEW-RELEASE.json)

The final native release also refit all 33 held-out genes for each of the full Zeisel and Allen VISp references. Eight of 224,730 predictions differed from the original by more than 10⁻⁷. Each occurred among the 14 cell–gene fits flagged for tied distance at the 50th neighbor. The largest absolute difference was 0.1092 in normalized expression. Across all other fits the largest difference was 7.11 × 10⁻¹⁵. The maximum change in a gene's Spearman coefficient was 0.000109 and both dataset medians still round to the published 0.203. Inspect `neighbors-summary.tsv` and rerun the matching source version for exact neighbor membership at a tied cutoff. [Full-size comparison and tie audit](REVIEW-FULL-PREDICTIONS.json) · [Verified source references](REVIEW-REFERENCES.json) · [Scientific custody](REVIEW-RETENTION.json)

The method-paper comparison tests recovery of genes measured in both assays. It supplies no spatial ground truth for genes missing from the assay. The application paper P009 used SpaGE separately for missing clock features and as an input to TISSUE. [P009 source and study evidence](PAPERS.md)
