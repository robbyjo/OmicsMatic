# Compare gland densities

**Check the sampling unit before interpreting a p-value.** Glands within an image can be correlated. Welch tests use individual glands as independent observations. The paired test compares two arithmetic means per image, giving each image the same weight. If several images come from one donor, check the donor structure separately. All tests here are two-sided with nominal 95% intervals and unadjusted p-values.

The [R046 study](https://doi.org/10.1038/s41586-024-07571-1) and its [analysis notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/3_compare_T_cells_R.ipynb#L561) motivate this Java calculation. It implements the numerical comparisons underlying the density facets. The historical ggpubr release is unknown. Plot rendering, the [separate gland annotation workflow](gland-roi.md) and negative binomial models have different inputs and checks.

## Run on the authors’ table

Save the [public regions.csv](https://raw.githubusercontent.com/Teichlab/PanGIAtlas/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/tables/regions.csv) without changing its headers. Add the exact exclusion name for the notebook's sensitivity analysis. With no exclusion the command still reports the full set and individual image tests.

```sh
java -jar omicsmatic.jar gland-roi density --format r046 --input regions.csv --out density-check --exclude-image "RE_IBD_20221220_B18-150-1_B17-31592-1_B18-150-1_B17-31592-1_Scan1.ome.tiff [resolution #1]"
```

The CSV reader uses `image_name`, `roi_id`, `area_um2`, `Text` and the original five `counts_` columns. Control labels contain lowercase `control`. Other labels must begin with `MUC6_`. Counts are divided by each gland's area in square micrometres. The five original measurements include a literal phenotype named `NA`. Preserve that string when importing the results. The sum over all five is `cell_all`. Only the three CD4+, CD8+ or TCRgd+ subsets contribute to `Tcell_all`.

## Use your own long table

```sh
java -jar omicsmatic.jar gland-roi density --format tsv --input measurements.tsv --out comparisons
```

Use a tab-separated header with `image`, `gland`, `group`, `area_um2`, `phenotype` and `count`. You can combine per-gland rows from [gland-roi count](gland-roi.md) after adding a unique image name to each section. Use counts and measured area. The pooled group table cannot recover per-gland densities. The phenotypes of those outlines differ from the published CSV panel.

Each image and gland combination must have one group (`control` or `MUC6+`), one finite positive area, and one row per measured phenotype. Supply the same panel for every gland. Include measured zeros explicitly and leave unmeasured observations out of the analysis until resolved. Counts must be nonnegative integers up to 2,147,483,647. An optional `--exclude-image` must exactly match one image.

## Review results and warnings

- `densities.tsv` gives counts and densities per gland. `image-means.tsv` shows the arithmetic mean of individual densities by image, phenotype and group.
- `results.tsv` reports control minus MUC6+, its standard error, degrees of freedom, t statistic, p-value and lower and upper limits. `all` uses all images. `by_image` uses the named image. `excluded` leaves out the named image. Sample sizes count glands for Welch and images for paired tests.
- Pairing uses the image name. An incomplete pair blocks the paired test for that set. A single gland per group can contribute to a pair of image means even if the within-image Welch test is unavailable.
- **Review `WARNINGS.md` and `skipped.tsv` even on exit 0.** Missing pairs, too few observations and zero or essentially constant variation produce a skipped row with unavailable inferential fields. Check labels, count coverage and replication. Exit 3 means restore the missing file. For exit 2 correct the indicated input or option. Retry with a fresh output directory.

## Validation on the deposited data

[Reproducible checks](gland-density/RESULTS.json) cover 187 glands, six images, 1,309 densities and 84 image means. The notebook records R 4.2.2. We used an independent [R t.test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/t.test.html) calculation with R 4.6.1. Of 70 planned comparisons, 61 have finite results. One image had a single gland per group for all seven measurements. Two additional panels had all-zero observations and undefined R statistics. The Java output explicitly flags all nine.

| Tcell_all | Glands, Welch | Images, paired |
| --- | ---: | ---: |
| All six images | 0.31931 | 0.24991 |
| Five images after the notebook exclusion | 0.00478 | 0.16425 |

These are calculated p-values from the released table. Keep both comparisons visible and choose the sampling unit based on study design.

To repeat the check with Python, R and Java, place the two pinned files in a local source directory or add `--download` where permitted. The [verifier](../../tools/literature/cohort_workflows/verify_gland_density.py) checks both hashes before comparing the tables. It reads the notebook without executing it. The native command needs only Java.

```sh
python tools/literature/cohort_workflows/verify_gland_density.py --jar omicsmatic.jar --sources sources --out verified --download
```
