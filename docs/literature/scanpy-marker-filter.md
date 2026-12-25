# Select markers after Wilcoxon ranking

The native Java [Wilcoxon command](scanpy-wilcoxon.md) can now filter a ranked marker table. It reads log1p expression and the same cell groups used for ranking. The default still writes the unfiltered rankings alone. The two optional rules answer different questions.

## Choose fold change and a P-value cutoff

For [R046](https://doi.org/10.1038/s41586-024-07571-1), the authors report a minimum log fold change of 0.25 and a P-value cutoff of 0.05 before gene-set analysis. They do not state the P column, equality rule or whether absolute changes were used. The following example selects positive changes using adjusted P and strict inequalities. Confirm those choices before interpreting a study result.

```sh
java -jar omicsmatic.jar scanpy-tools wilcoxon --matrix expression.tsv --cells cells.tsv --filter-markers cutoffs --min-fold-change 0.25 --max-p 0.05 --p-column adjusted --out selected
```

- Set `--p-column adjusted` to use P values corrected across all genes tested for each target, or `--p-column raw` to use unadjusted values. The raw option issues a warning. Both cutoffs and the column are required.
- Each row must have a reported log2 fold change **greater than** the minimum and a P value **less than** the maximum. With a named reference, selection uses that pair. Detection fractions do not affect this rule.
- Prepare the cells and features before ranking. The R046 methods describe sampling at most 200 cells per cell type per donor and removing ribosomal and mitochondrial genes. The command does not perform this preparation, gene-set analysis or the separate donor-level DESeq2 comparisons.

## Choose Scanpy detection filtering

```sh
java -jar omicsmatic.jar scanpy-tools wilcoxon --matrix matrix.mtx --genes genes.tsv --cells cells.tsv --filter-markers scanpy --min-in-group-fraction 0.25 --max-out-group-fraction 0.5 --min-fold-change 1 --out detected
```

The example shows the [Scanpy defaults](https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.filter_rank_genes_groups.html). A gene must have nonzero expression in more than 25% of target cells and fewer than 50% of other cells, with a log2 fold change above one. There is no P-value filter. Fractions use the interval [0, 1]. Both modes accept a nonnegative minimum log2 fold change. Use `--compare-abs true` to test its magnitude without changing its sign in the results. `--rankby-abs` controls the ordering separately.

**A named reference can change how to read these results.** For example, if you rank A against B with C also present, the detection filter compares A with B and C combined. It recomputes the log-mean contrast against the complement in double precision. The published pair statistics stay A versus B. When ranking against the rest, the filter takes the stored single-precision fold changes from that ranking, including the selected averaging convention. See the [1.13.0 implementation](https://github.com/scverse/scanpy/blob/1.13.0/src/scanpy/tools/_rank_genes_groups.py).

## Read the output

Check `WARNINGS.md` and `analysis-status.json` first. Within `results/` the command retains `markers.tsv`. With filtering enabled it also writes the following tables.

| File | Contents |
| --- | --- |
| `selected-markers.tsv` | Passing rows only, retaining original scores, estimates, P values and order |
| `filtered-markers.tsv` | All ranks, with rejected names blank in place of Scanpy's missing names |
| `marker-filter.tsv` | Original gene, one-based rank within group, selection flag, reasons, contrast actually used and tested P value, or `NA` for detection mode |

**If no markers pass, skip downstream enrichment for that group.** Check the rejection reasons and selected contrast. The selection table has just a header if every group is empty. Filtering follows `--top` without filling rejected positions. Omit `--top` to evaluate all genes. The existing ranking tie policy can affect which genes reach the cutoff. Signed or standardized input with `--scale as-is` cannot supply fold changes. Restore the log1p matrix and rerun in a fresh directory. Cells sharing a donor are correlated. Use replicate-aware inference for donor-level conclusions.

## Verification

Across 14 comparisons, Java agreed with Scanpy 1.13.0 on 3,105 decisions, including 543 selections and 2,562 rejections. The counts reuse genes across settings and count dense and sparse runs once. All four output tables matched between formats. For the bundled PBMC comparison of CD19+ B cells with CD14+ monocytes, the illustrated cutoffs selected 184 of 765 genes using adjusted P and 217 using raw P. The default detection rule selected 66 genes. These controls validate the calculations. They do not reproduce R046's cohort or establish its choice of P values.

Use the pinned [comparison record](scanpy-marker-filter/RESULTS.json) and an isolated Python environment with Scanpy 1.13.0. From the repository root, run the following command with an unused destination.

```sh
python tools/literature/scanpy_markers/filter_compare.py --jar build/cli/omicsmatic-0.4.1.jar --out checked
```

The checker uses the archived test matrix, synthetic cases and the PBMC data packaged with Scanpy. It checks adjusted-P selection against `get.rank_genes_groups_df`, raw-P selection against the unadjusted rank results, and detection masks against `tl.filter_rank_genes_groups`. It matches tied scores by gene and group. Python is needed only for these reference checks. If that environment cannot be installed, skip the comparison and record the missing dependency.
