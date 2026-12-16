# Quasirandom neighborhood plots by organ

The [R046 analysis notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/3_healthy_analysis/2_Differential_abundance_analysis/01_MiloDA_age_by_organ_comparison.ipynb) displays neighborhood log fold changes by annotation. It orders groups by a pooled median, spreads observations with [ggbeeswarm](https://github.com/eclarke/ggbeeswarm/blob/main/man/geom_quasirandom.Rd) and marks a separate median for each organ and annotation. The native command implements this first annotation-level layer for the [human gastrointestinal atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/).

```sh
java -jar omicsmatic-0.4.1.jar ggbeeswarm age-organ --input neighborhoods.tsv --out age-plot
```

## Warnings and required actions

- **Check annotation and order.** Supply a headered TSV with one row per neighborhood, `organ`, `anno_group` and a finite `logFC`. Remove unannotated rows explicitly as in the notebook. Use stomach, duodenum, ileum or colon. Maintain the original row order for ties.
- **Check the density convention.** The study does not specify the ggbeeswarm release here. The default follows ggbeeswarm 0.7.3 with vipor 0.4.7 and modern R density coordinates. Set `--old-coordinates true` for the pre-R-4.4 density grid. Interpret the display alongside the original statistical results. This layer computes no differential-abundance tests or significance overlays.
- **Exit 3 (SKIP3)** means the input is missing. Restore it. **Exit 2 (FAIL2)** means an annotation, measurement, option or calculation failed. Check stderr and `WARNINGS.md`, correct the problem and choose a new output directory.

## Reading the outputs

`medians.tsv` reports sample sizes, pooled and organ-specific medians and the panel width. Level 1 has the highest pooled median. Ties preserve first appearance. Organ panels retain the common annotation levels. Within a panel, the default half-width is 0.4 times its smallest occupied level gap or 0.4 for a single level.

`points.tsv` links each original data row to its group level, signed offset and final position. The first-ranked value gets a centered placement. Subsequent ranks use the base-two van der Corput sequence with first-occurrence tie breaking. Density scales each offset using a 1,024-point Gaussian estimate with the R normal-reference bandwidth multiplied by 0.5. The SVG uses a shared symmetric horizontal logFC scale. Black dots indicate organ-specific medians. Point titles identify input rows. The typography and palette are local rendering choices.

## Verification

Only the comparison requires R and Python 3.11 or later. [The reference](ggbeeswarm/reference.R) uses the actual ggplot2 and ggbeeswarm layers. [The verifier](ggbeeswarm/verify.py) checks 297 synthetic observations, 18 medians, tied and singleton groups, omitted categories, escaped labels, SVG point counts and failures. It compares numeric positions before rendering.

```sh
python -B docs/literature/ggbeeswarm/verify.py --java /path/to/java --jar /path/to/omicsmatic-0.4.1.jar --rscript /path/to/Rscript --work new-check --receipt positions.json
```
