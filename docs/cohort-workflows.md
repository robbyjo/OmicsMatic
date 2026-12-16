# Human tissue and cohort workflows

The [December 2026 catalog](literature/catalog-20261215/README.md) records the operation used by each study. A validated operation covers only the named part of the analysis. Run the executable with a new output directory for each command.

**SKIP3 means the analysis did not run.** Restore the named input, licensed installation or version-matched runtime. Verify its data and model files before retrying. **FAIL2 means the result is unusable.** Check the diagnostic, correct the inputs or runtime, and rerun in a fresh directory. Review any `WARNINGS.md` before using a successful result. Keep original tables, units and identifiers available.

## Tissue regions

[PanGIAtlas](https://doi.org/10.1038/s41586-024-07571-1) study R046 used [calibrated region polygons](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/2_cell_quantification_v2_all.ipynb#L1803-L1809) and [region-level count models](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/3_compare_T_cells_R.ipynb#L1276-L1277). Both commands run in Java. The independent comparison uses R.

```sh
java -jar omicsmatic.jar study-stats regions --input cells.tsv --polygons polygons.tsv --scale 0.4983437248734626 --out membership
java -jar omicsmatic.jar study-stats nb-counts --input counts.tsv --reference Control --out fit
java -jar omicsmatic.jar study-stats nb-counts --input counts.tsv --reference Control --adjust image_id --out adjusted
```

Use tab-separated columns. For `regions`, supply `image, cell, x, y` in cell units and `image, region, x, y` in vertex order. Match image identifiers exactly. The scale converts polygon coordinates to cell units and defaults to 1. The example converts pixels to micrometres for these slides only. Supply one simple planar ring per region without holes or self-intersections. Points in overlapping regions can count more than once.

`results.tsv` lists matching pairs. Codes follow [sp](https://rdrr.io/cran/sp/man/point.in.polygon.html), with 1 for interior, 2 for edge and 3 for vertex. Exterior points contribute to the tested denominator in `counts.tsv` only. Check missing-image warnings. For a cell subtype, count the assigned cells of that subtype per region and retain regions with zero matches.

For `nb-counts`, supply `count, group, area` and the optional numeric adjustment column. Counts are nonnegative integers. Area must be positive. Use two groups and choose the baseline. The [MASS glm.nb](https://rdrr.io/cran/MASS/man/glm.nb.html) comparison fits a log-linked negative-binomial mean with a freely estimated log-area slope. The image-adjusted example uses the study's numeric identifier as one continuous term. The analysis assumes independent regions. It provides model-based standard errors, two-sided Wald probabilities, size theta and log likelihood. Rank loss, failed convergence and unstable dispersion stop the fit. Check sparse groups and collinearity.

### Reproduce the comparison

Use Python 3.10+, Java 17+ and R with sp 2.2-4 and MASS 7.3-65. The command below can fetch the four public inputs. For an offline run, omit `--download`. Take both notebooks named above and both CSV files in [the pinned tables folder](https://github.com/Teichlab/PanGIAtlas/tree/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/tables). Put the four original files together in `inputs`. The verifier checks their SHA-256 hashes before running [the R controls](../tools/literature/cohort_workflows/check_tissue.R).

```sh
python tools/literature/cohort_workflows/tissue_check.py --download --sources inputs --jar omicsmatic.jar --out tissue-check
```

Compare all 19,671 centroids across 187 regions, including the 645 positive assignments, against sp. All 187 regional totals and all 935 category counts agreed with the released tables. Compare six area-adjusted and one image-adjusted model with MASS, plus the seven reported theta estimates in the authors' notebook. The six models include the four specified cell classes, the unassigned category and the authors' sum of three selected classes. Both builds reproduced all 22 coefficients, standard errors, Wald statistics and P values at the precision shown in the notebook, including its one upper bound. The maximum absolute difference from the direct R estimates and standard errors was below 1 × 10⁻⁹. These checks begin at released centroids and counts. They do not test the original image acquisition or segmentation.

## Study comparisons and limits

| Command | What was tested | What still needs attention |
| --- | --- | --- |
| [Cellpose](literature/cohort-workflows/CELLPOSE.md) | Original-runtime controls, mask comparison and expansion | The catalog includes a laboratory service and a derived pipeline. Verify image preparation, calibration, weights and exact release before using results. |
| [AmpliconClassifier](literature/cohort-workflows/AMPLICONCLASSIFIER.md) | Public tumor reconstructions and version comparisons | For GLASS, 0.4.11 agreed with 124 of 297 feature triples and 0.4.13 agreed with all 297. The deposit lists 0.4.12. Record the version. |
| [FreeBayes](literature/cohort-workflows/FREEBAYES.md) | Original caller and Java on public human data, plus two supplement checks | **Only 1 of 100 pooled P139 allele-count pairs matched the historical table.** The public reads and historical data have different totals. The same-input run matched genotype, depth, allele and strand counts. One complete public VCF row differed in QUAL. P198 and P202 individual-level runs remain skipped. |
