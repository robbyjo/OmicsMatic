# Xenium transcript maps

[Hwang et al., Nature, R045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) used Xenium Explorer to inspect detected transcripts in human prefrontal cortex before bioinformatics analysis. The authors do not specify the Explorer version, viewport or display settings. This native Java viewer covers that inspection step on prepared coordinates. The [vendor's transcript view](https://www.10xgenomics.com/support/software/xenium-explorer/latest/tutorials/interface-and-features/nav-transcripts) supplies the default quality convention. Downstream cell and nuclear maps are covered separately in [SpatialData](spatialdata.md).

## Input

Export one slide or a documented subset to a UTF-8 tab-separated table with a header. Gzip inputs must use the `.gz` suffix. Keep these [Xenium output fields](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-understanding-outputs) in any order. Extra fields are ignored.

| Field | Meaning |
|---|---|
| `transcript_id` | Unique text ID, including IDs without a cell assignment |
| `feature_name` | Gene or control name |
| `x_location` | Finite horizontal position in micrometres, increasing rightwards |
| `y_location` | Finite vertical position in micrometres, increasing downwards |
| `qv` | Finite, nonnegative Phred quality value |

Use original transcript locations in image coordinates with a top-left origin. The viewer does not load Parquet, Zarr, morphology images or segmentation polygons. Keep slides separate. Each selected observation becomes one SVG circle. For large slides prepare a manageable subset first. The viewer reads the table twice and keeps input IDs in memory while checking uniqueness.

## Run

```text
java -jar omicsmatic.jar xenium-view map --input slide.tsv.gz --out overview --no-config --no-log
java -jar omicsmatic.jar xenium-view map --input slide.tsv.gz --genes A,B --view 5,12,25,100 --show-low true --out detail --no-config --no-log
```

Choose new output directories. Substitute the feature names in your table for the example labels. No external software is required for rendering.

* The default view spans every input position, including positions later hidden by gene or quality filters. An axis with a single coordinate gets a margin of 0.5 µm on each side. Set `--view xmin,ymin,xmax,ymax` to restrict both axes with inclusive limits. The same scale applies to x and y.
* All features, including controls, are eligible by default. Use `--genes` for exact, comma-separated names without padding. The legend follows the selection order or first appearance in the table.
* QV ≥ 20 is visible by default. Supply `--show-low true` to show lower scores in grey. The setting is a documented display default and cannot be inferred for R045. The command includes unassigned transcripts and retains coincident points in input order. A later circle may obscure an earlier one.

Open `map.svg` for the plot, scale bar, feature legend and hover labels. Use `points.tsv` for full-precision positions and every displayed ID. In `counts.tsv`, `slide_total` counts each feature across the input before filters. The `view_q20` and `view_below_q20` columns count positions in the viewport on each side of the quality threshold. The `displayed` column includes low scores only if requested. Absent selected features remain in the table with zero counts.

**SKIP3** means the input file is missing. Restore it and use a new output directory. **FAIL2** means the data or options require correction. Check the header, unique transcript IDs, finite coordinates, nonnegative quality and increasing viewport limits. Review stderr, `analysis-status.json` and any `WARNINGS.md`. An empty view is a completed analysis with a warning. Check selection names, quality and the viewport before interpreting it.

## Verification

Run [the verifier](xenium-view/verify.py) with Python 3.11 or newer, a Java executable, the JAR, an existing scratch directory and a new report path.

```text
python docs/literature/xenium-view/verify.py --java /path/to/java --jar omicsmatic.jar --source scratch --out xenium-check.json
```

The verifier computes expected selection, counts and pixel positions independently on nine synthetic observations. It parses SVG to check coordinates, feature names, colours and physical scale, compares repeat renders byte for byte and checks missing-input and duplicate-ID handling. This measures numerical and rendering consistency. It does not compare with proprietary GUI pixels or reproduce the paper's tissue images.
