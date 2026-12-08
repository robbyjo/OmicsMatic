# TISSUE spatial-expression uncertainty

TISSUE estimates how much an imputed spatial expression value can vary, calibrates that estimate against genes hidden during prediction, and propagates uncertainty into comparisons between cell groups. OmicsMatic provides Java prediction, spatial graph construction, calibration, interval evaluation, multiple-imputation t-tests, and the mouse study's concordant differential-expression rule. The original Python adapter supports both the published 1.0.1 code and the P009 study snapshot. [Method paper](https://doi.org/10.1038/s41592-024-02184-y) · [Original software](https://github.com/sunericd/TISSUE/tree/ffc35998004ecf44eaf2aedf774c2f6a2292e7b9) · [P009 study use](PAPERS.md)

## Predict and calibrate

```sh
omicsmatic tissue predict-spage --spatial spatial.tsv.gz --reference rna.tsv.gz \
  --targets target-genes.txt --calibration-genes measured-genes.txt \
  --folds 10 --n-pv 10 --seed 444 --initial-seed 0 --out predictions

omicsmatic tissue intervals --release p009 --predicted predictions/predictions.tsv \
  --observed predictions/observed.tsv --calibration-genes predictions/calibration.txt \
  --coordinates coordinates.tsv --neighbors 15 --weight exp_cos \
  --grouping kmeans_gene_cell --k 4 --k2 1 --n-pc 15 --n-pc2 15 \
  --alpha 0.33 --symmetric false --out calibrated
```

Expression matrices use a leading `cell_id` column and unique gene headers. Supply normalized expression. The predictor lowercases gene names, fits the full shared panel for target genes and refits SpaGE after removing each fold of calibration genes. Explicit target genes measured in the spatial input remain in the full target fit, as in the original. For evaluation, hide the measured target before that fit. Two random states matter. The initial fit uses `--initial-seed` or `--initial-rng-state`; the upstream fold shuffle resets the generator using `--seed`, and subsequent fits share that stream.

The interval command also accepts predictions produced by another method, including Tangram. Calibration columns must contain out-of-fold predictions for genes measured in the same spatial cells. Use `cell_id,x,y` for coordinates, or supply `--graph` with directed `cell_id,neighbor,weight` edges and self-edges. The native fixed-radius graph follows Squidpy 1.2.3. Its rows index the cells found as nearest neighbors and its columns index the search centers. Without an explicit radius, the cutoff is the upper quartile plus 1.5 times the interquartile range of nonzero neighbor distances. `tissue graph` exports these edges for inspection.

For each cell and gene, TISSUE computes a weighted root-mean-square deviation of neighboring predictions from the center cell's prediction. It adds one by default. The calibration score is the absolute held-out residual divided by this local scale. The release and study differ in how they weight neighbors. In 1.0.1 the default exponential cosine weights use ten PCA dimensions. P009 can use uniform weights, raw-expression exponential cosine weights, or supplied spatial connectivity weights. Its mean-normalization option also changes the scale. Species, gene identifiers and expression units should agree across inputs.

`--symmetric false` calibrates the lower and upper residual tails separately. Groups with fewer than 100 usable scores in a required tail borrow pooled scores. The cutoff uses NumPy's linear quantile at `ceil((n+1)(1-alpha))/n`. Exact-zero residuals are excluded for interval calibration. See `thresholds.tsv`, `variability.tsv`, `scores.tsv`, `residuals.tsv`, `groups.tsv`, `lower.tsv` and `upper.tsv`. To replay a saved grouping exactly, supply the cell-by-gene group matrix with `--groups`.

## Test a cell-group difference

```sh
omicsmatic tissue mi-ttest --predicted predictions/predictions.tsv --fit calibrated \
  --conditions conditions.tsv --group1 Near --group2 Far --n-imputations 100 \
  --symmetric false --seed 0 --out contrasts
```

The condition table has `cell_id,condition` columns. The named contrast reports group 1 minus group 2. For near-versus-far, supply the labels used in that study's cell selection. The command draws residuals from the empirical score distributions, combines between- and within-imputation variance, and writes the pooled mean, t statistic, degrees of freedom and two-sided p-value to `mi.tsv`. This part of TISSUE includes zero residuals, trims scores strictly below each tail's 80th percentile and borrows the global distribution when local counts are small. For exact replay after earlier randomized steps, supply the original NumPy pre-imputation `--rng-state` in place of `--seed`. [Study analysis](PAPERS.md) · [Source replay](ORIGINAL.md)

`tissue evaluate --intervals TABLE --out NEW` computes the paper's coverage curves and calibration error. Generate the long table with `tissue intervals --long true` and supply **independent measured test genes** for an empirical coverage claim. The published evaluation excludes zero observations, predictions and uncertainty scales and counts strict interior hits. An endpoint equal to the measured value is a miss. Fold-weighted coverage can differ from pooling all cell-gene entries. [Coverage benchmark and source definitions](REVIEW.md)

`tissue concordant-de --input TABLE --out NEW` applies P009's rule to the SpaGE and Tangram t and p columns. A gene is selected when both p-values are below the study threshold and both t statistics have the same nonzero sign. [Source observations](PAPERS.md)

## Numerical validation

The final JAR reproduced all 53,744 directed edges in the 3,405-cell mouse tutorial and all 5,062 edges in the 320-cell subset. Across six interval settings, the largest absolute difference across 1,537,100 group, calibration and interval entries was 2.42 × 10⁻¹³. The 10-fold expression fit agreed across all 108,960 predictions within 5.78 × 10⁻¹⁵. For 32 genes, direct upstream and Java multiple-imputation testing agreed across 320 reported fields within 3.04 × 10⁻¹³ using the same pre-imputation random state. [Native comparisons](NATIVE-COMPARISON.json) · [Original software comparisons](ORIGINAL-COMPARISON.json)

Coverage on held-out genes is a separate measurement. In the P009 mouse stratum, 13,925 of 17,304 eligible entries fell inside nominal 90% intervals (80.47% pooled, 80.60% fold-weighted). Seven mouse datasets and the two independent nested holdouts are described in the benchmark review. [Study profile and limitations](PAPERS.md) · [Mouse benchmarks](REVIEW.md)

## Warnings and required action

- **Missing input, Python runtime or upstream source (exit 3).** Restore the file named in `WARNINGS.md`, select the installed runtime/source described in the original guide, and retry in a fresh output directory. Native commands use the project JAR. [Original runtime setup](ORIGINAL.md)
- **Invalid input or impossible PCA (exit 2).** Check identifiers, graph self-edges, calibration-gene overlap and the number of observations and genes in *each* fitted group. P009 runs within-group PCA even when only one cell cluster is requested. The study's 15-PC setting can fail on smaller panels. Supply a feasible dimension and document a sensitivity run, or restore the original group assignments.
- **Undefined intervals or tests.** Too few finite nonzero calibration residuals for the requested alpha can produce undefined bounds. Check `thresholds.tsv` and the recorded warnings. A missing group leaves the original zero endpoints, which have no assigned calibration. Empty trimmed score tails and constant groups can make MI statistics undefined.
- **Coincident spatial cells.** Exact cutoff ties are reported. For a historical environment with different neighbor tie handling, supply its saved graph. The native search was compared with the original Squidpy/scikit-learn Linux graph on the mouse tutorial. [Native numerical comparison](NATIVE-COMPARISON.json)

[Packaged validation](BUILD.json) · [Scientific restoration record](NATIVE-RETENTION.json)
