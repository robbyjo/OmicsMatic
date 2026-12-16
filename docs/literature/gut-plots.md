# Pan-GI atlas figure cells

These three commands implement selected [R046](https://doi.org/10.1038/s41586-024-07571-1) figures. Inputs are tab-separated, with a header. Use processed data at the indicated step. The plots do not fit the variance model or perform differential expression or deconvolution.

```sh
java -jar omicsmatic.jar gut-plots variance --input variance.tsv --python python --out variance
java -jar omicsmatic.jar gut-plots correlations --input correlations.tsv --rscript Rscript --out correlation
java -jar omicsmatic.jar gut-plots deg --input dea.tsv --pairs pairs.tsv --python python --out counts
```

* [adjustText](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/3_healthy_analysis/1_Atlas_breakdown_and_variance_analysis/02a_Variance_calculations_level_1_annot_allages.ipynb#L1458-L1465) takes `cell_type sampleID overall`. Join the counts and fractions first using the intended cell-type names. The sampleID field is a count. Only points with fewer than 400 samples and positive explained variance receive labels. Check the shifted coordinates in `positions.tsv`.
* [ggrepel](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/5_Bulk_deconvolution/02_panGI_bulkdeconvoltuion_geneandcelltypecorrelations_rl20.ipynb#L535-L542) takes `gene x corr highlight`. Provide unique labels, positive integer display positions, correlations and yes/no flags for the selected points. This uses the GSE111889 cell-type plot settings. Review `points.tsv` for requested labels. The provider can omit labels in dense regions.
* [plotnine](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/1.DEA_TF.ipynb#L330-L336) takes `gene cell_type type padj log2FoldChange` plus `source target` pairs. Use the key following PSBULK_ as type. All_celltypes becomes SI and all other keys become EXT. Rows pass with adjusted P ≤ 0.05 and absolute log2 fold change > 0.5. Counts include repeated rows, so prepare one observation per intended test. Literal NA statistics are excluded with a warning. Only observed positive counts enter `counts.tsv`. Color indicates participation on either side of a pair. The dashed line corresponds to 10 genes.

Read `plot.pdf` and `versions.txt`. For the label plots, the default seed is 42. Fonts, versions and rendering time limits can change the layout.

**SKIP3** means restore missing inputs or install the required provider. For variance use numpy, matplotlib and adjustText. For counts use numpy, matplotlib, pandas and plotnine. For correlations install ggplot2 and ggrepel in R. **FAIL2** means check headers, value ranges, empty contrasts and provider errors. Review `WARNINGS.md` and any `provider.log`, then retry with a new output path.

## Reference check

Use the three notebook links above at the pinned commit. Download raw files as `adjusttext.ipynb`, `ggrepel.ipynb` and `plotnine.ipynb` in one directory. Run `gut-plots/verify.py --notebooks DIR --java JAVA --jar JAR --rscript RSCRIPT --work NEW --receipt NEW.json` with Python 3.11+, the provider packages, pypdf and R dplyr. The verifier checks the three file hashes before running selected plotting cells. The reference uses the same input data and compares adjusted label coordinates, counts, classifications and PDF drawing instructions on synthetic boundary cases. Python drawing instructions must agree exactly. R line endpoints and text origins can differ by one displayed unit (0.01 PDF points). Text content and all other R instructions must agree exactly. The checks exclude other notebook cells and study-wide conclusions.
