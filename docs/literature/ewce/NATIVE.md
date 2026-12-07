# Native EWCE enrichment

`ewce enrich` tests whether a gene list has an unusually large sum of expression specificity in each cell type. It takes a prepared matrix with genes in the same order as the original EWCE reference. Use the upstream command to start from an R CellTypeDataset, perform species mapping, or generate cell-type- or length/GC-matched draws. [EWCE 1.16.0 source](https://bioconductor.posit.co/packages/3.21/bioc/src/contrib/EWCE_1.16.0.tar.gz) · [Original command](ADAPTER.md)

```sh
java -jar omicsmatic-0.4.1.jar ewce enrich \
  --specificity specificity.tsv.gz --hits target-genes.txt --background background.txt \
  --level 1 --reps 100000 --seed 1 --out factor-enrichment
```

The tab-separated matrix begins with `gene` or `hgnc_symbol`, followed by unique cell-type labels. Supply one row per gene and finite, nonnegative specificities. Gene lists contain one identifier per line with no header. UTF-8 and gzip inputs are supported. Match the symbols, species, cell labels and matrix row order to the intended reference. When the study defines its own eligible background, include the hit genes in that list. Omitting the background uses the matrix genes as the universe and emits a warning.

EWCE first intersects the unique hits with the provided background and tests its minimum hit count at that point (default four). It then removes genes absent from the specificity matrix. `hit-membership.tsv` shows the disposition of every input hit. The native command samples without replacement across the resulting background in matrix order, including the eligible hits. It uses the one-core R Mersenne-Twister stream with rejection sampling. Native defaults are 100 replicates and seed 1. P035 reports 100,000 replicates. The selected level labels an already prepared matrix.

For each cell type, `results.tsv` reports the inclusive upper-tail count divided by the number of replicates, the ratio of the hit sum to the bootstrap mean, the deviation from that mean in sample standard deviations, and the within-list corrected probability. Zero exceedances yield a reported empirical probability of zero. `sums.tsv` preserves the denominator, exceedance count, hit sum, bootstrap mean and standard deviation. Undefined values remain visible in the table and trigger a warning. `--mtc BH` is the default. Other choices are `fdr`, `holm`, `bonferroni` and `none`. `--sort false` returns the original cell-type order.

Use `--bootstrap-sums true` to export every replicate's sum in matrix cell-type order. With `--draws replicates.tsv --reps N`, the command instead reads N rows of tab-separated gene identifiers in place of generating random draws. Each row has one field per eligible hit. Repeated identifiers within a row contribute once, matching EWCE's membership test. Omit the seed for draw replay. The output manifest records input hashes, eligibility counts, draw method and output hashes.

## Correcting across multiple gene lists

P035 adjusted across cell types and gene lists within region and dataset. Assemble a table of raw probabilities with these tab-separated columns in order — `stage`, `dataset`, `region`, `cell_class`, `cell_type`, `factor`, `p`. Supply the complete tested cell-type by factor grid for each family, including nonsignificant results. Comparison runs with alternative background or target-list definitions need their own input table. [Study Methods](https://www.nature.com/articles/s41586-025-09820-3)

```sh
java -jar omicsmatic-0.4.1.jar ewce adjust-study --input raw-probabilities.tsv --out adjusted
```

`families.tsv` reports the number of cell types, factors and tests for every stage, dataset and region. `adjusted.tsv` reports the BH-adjusted probabilities under the same six identifying columns and can be passed directly to `magma-celltyping combine-results`. The command rejects duplicate observations and incomplete grids among the supplied factors and cell types. Check the recorded family sizes against the study, since an entirely omitted factor or cell type leaves a smaller complete grid.

**Skipped or failed analyses.** Exit 3 indicates a missing input. Restore the named file and choose a fresh output directory. Exit 2 indicates malformed input, an unavailable destination or another processing error. The console and `WARNINGS.md` identify the problem. An existing output directory is preserved. Successful runs with a filtering or numerical warning record `completed-with-warnings` in `analysis-status.json`.
