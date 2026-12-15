# Distributions and point intervals with ggdist

The commands analyze a numeric sample column in TSV, CSV or gzip-compressed input. Use `--group` for separate distributions and a new directory for each output.

```sh
java -jar omicsmatic.jar ggdist pointinterval --input measurements.csv --value effect --group cell_type --out intervals
java -jar omicsmatic.jar ggdist eye --input correlations.tsv --value Pearson --group group_label --orientation vertical --side both --out correlations
java -jar omicsmatic.jar ggdist slabinterval --input values.tsv --group model --lower 750 --upper 250000 --scale log10 --out tss
java -jar omicsmatic.jar ggdist original --stat eye --input correlations.tsv --value Pearson --group group_label --orientation vertical --side both --out upstream
```

### Statistical coordinates

The commands compute medians and equal-tail intervals. The default plotting widths are 0.66 and 0.95. Supply `--widths` to change them. `--lower` and `--upper` move outlying raw measurements onto the boundary. `--limit-lower` and `--limit-upper` exclude measurements outside the stated raw-scale range. Clipping and censoring precede the optional log10 transformation. Nonpositive values on a log10 scale have no finite plotting coordinate and are omitted with a warning.

`intervals.tsv` reports group, width, median and quantile limits in plotting coordinates. Native `intervals-data-scale.tsv` converts these computed values back to input units. On a log10 axis the back-transformed median can differ from a median computed directly in the original units. `plot.svg` displays the selected orientation and side. `slab.tsv` exposes plotting coordinates, probability densities and empirical CDF. `bins.tsv` adds histogram counts and edges.

Native `slabinterval` uses Scott breaks unless `--bin-width` supplies a width aligned at zero. Native `eye` uses the default ggdist 3.3.3 trimmed Gaussian estimator, Sheather–Jones direct plug-in bandwidth, estimated boundaries and reflection. Sparse samples can trigger the upstream bandwidth fallback. A constant sample yields a three-point layer with infinite density at its observed value. These methods accept unweighted numeric observations. [ggdist 3.3.3 source](https://github.com/mjskay/ggdist/tree/v3.3.3)

Native `ggdist dots` exports dot centers and an SVG. Supply the physical panel dimensions and a dot diameter for a specific layout. `ggdist original --stat swarm` runs the R graphics device and records its panel geometry and rendered points. Use `--color COLUMN` for source-supplied #RRGGBB values and `--alpha COLUMN` for opacity. Run `ggdist dots --help` for sizing, grouping and baselines.

### P153 prediction properties

The manifest requires four columns, `dataset`, `biosample`, `model` and `file`. Paths can be absolute or relative to the manifest. The model names are `multiome_powerlaw_v3` and `scATAC_powerlaw_v3`. The workflow selects BMMC22, PBMC9 and Islets, excludes BMMC22_ID2_hi_myeloid_prog and removes promoters. Supplementary Table 6 also spells Islets as `islets`. The inclusive thresholds on `E2G.Score.qnorm` are 0.177 for multiome and 0.174 for scATAC.

```sh
java -jar omicsmatic.jar ggdist study-values --manifest prediction-files.tsv --metric dist_to_tss --out prepared
java -jar omicsmatic.jar ggdist slabinterval --input prepared/values.tsv --group model --lower 750 --upper 250000 --scale log10 --out dist-to-tss
```

The five metrics are enhancer size, raw or log10 distance to target TSS, enhancers per gene and genes per enhancer. The command deduplicates the appropriate region, region–gene pair or region–gene–distance tuple within each biosample. The output contains model, cluster and measurement. The original script restores a cached log10 distance file to bp before clipping and applying the log10 axis. When that cache is absent, its raw-distance branch writes bp into the cache and exponentiates again. The native raw-input example calculates physical bp directly. [Authors’ plotting script](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/5.Prediction_Properties/get_stats_within_cell_type.R) · [Study and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447104/)

### Running the original

`ggdist original` runs ggdist 3.3.3 in R and exports the ggplot layer and rendered PDF. Supply `--rscript` to select R and `--ggdist-lib` to select a private library. To install the pinned release and its dependencies in a permitted R environment, run `remotes::install_version("ggdist", version = "3.3.3", repos = "https://cloud.r-project.org", upgrade = "never")` with the desired library active. [Original release](https://github.com/mjskay/ggdist/tree/v3.3.3)

**SKIP3** means a required file, interpreter or package is unavailable. Restore the file or install/select the indicated runtime, then retry in a new output directory. **FAIL2** means an input or execution failed validation. Read `WARNINGS.md` for the affected column, row, setting or dependency.
