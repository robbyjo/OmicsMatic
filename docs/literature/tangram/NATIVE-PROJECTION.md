# Native Tangram annotation projection

`tangram project-cell-annotations` transfers an annotation from an existing Tangram 1.0.3 mapping onto the measured spatial observations. The command reads the two H5ADs directly and writes a tab-separated score table at `results/cell-type-scores.tsv`. It requires Java and a dense float32 or float64 mapping matrix. The mapping rows can represent individual cells or the clusters produced by an upstream cluster-mode fit.

```sh
java -jar omicsmatic.jar tangram project-cell-annotations \
  --mapping mapping.h5ad --spatial spatial.h5ad \
  --annotation subclass_label --out projected
```

The first column is `spot_id`. The remaining columns follow the order in which the labels appear in the mapping's observation annotation. The default annotation is `cell_type`. The mapping variable index must equal the spatial observation index in the same order. Scores are sums of the per-cell or per-cluster mapping weights. This projection leaves their scale intact and uses float64 arithmetic for the product with the integer class indicators. The input and output hashes, dtypes, axes and contributing row count appear in `manifest.yaml`.

**Constrained mappings.** Version 1.0.3 computes a temporary subset from `F_out > threshold`, then multiplies the complete transposed mapping matrix by the full annotation indicator table. Every mapping row contributes at every threshold. The native command records a warning in `WARNINGS.md` when it sees `F_out`. For an analysis that requires filtering, explicitly subset the mapping rows before projection. [Upstream 1.0.3 function](https://github.com/broadinstitute/Tangram/blob/5026048e8d057f1f54ec26fa9115c693a4caf09d/tangram/utils.py)

Missing categorical values yield an empty column label and zero weight for that category under finite input. The upstream encoder uses a temporary column named `cl`. If a string category also equals `cl`, the encoder overwrites and then deletes that column. Later string categories in first-observed order receive zero weights. The native regression tests cover both behaviors, numeric promotion, nonfinite multiplication, orientation and rejection of mismatched spot order. [Native tests](../../../src/test/java/org/jlinalg/cli/TangramProjectionTest.java)

## Comparison with the original Python package

The public Tangram mouse control has 26,431 reference cells, 9,852 spatial observations and 249 genes. A second, deterministic comparison samples 144 of those reference cells and 64 measured, nonempty spots. The original package trains a constrained mapping with a target count of 72, 25 CPU epochs and seed 42. Of its 144 learned filter probabilities, 144 exceeded zero, 72 exceeded 0.5 and none exceeded one. The original spot-by-type scores were identical at all three thresholds. [Public input generations](CONTROL-REFERENCE-GCS.json) · [Constrained control receipt](NATIVE-CONSTRAINED-ORIGINAL.json) · [Control preparation](../../../tools/literature/tangram/projection_control.py)

The packaged Java command matched every one of the 177,336 original scores in the full 18-type by 9,852-spot benchmark and all 1,024 original scores in the constrained 64-spot, 16-type comparison. Both comparisons matched the spot and category axes in order, with maximum absolute error zero. The Java constrained output TSV had the same SHA-256 at all three thresholds. The executable JAR used for these checks had SHA-256 `cc78defa5c7a93ff89d10fdf50a76332ce3147d522cb2fe8bc61d41e74cc38db`. [Original cluster comparison](NATIVE-CLUSTER.json) · [Original constrained comparison](NATIVE-CONSTRAINED.json)

To compare another mapping with the original 1.0.3 package, run the Java projection first, then use the qualified Python environment. The comparison checks every spot, annotation and value against a fresh call to the original function, including the float64 result dtype.

```sh
python tools/literature/tangram/compare_projection.py \
  --mapping mapping.h5ad --spatial spatial.h5ad \
  --annotation subclass_label --scores projected/results/cell-type-scores.tsv \
  --receipt comparison.json
```

The original CPU mapper, gene-expression projection and native annotation projection have separate qualification records. Native annotation projection begins with a completed mapping. [Original mouse control](../../../tools/literature/tangram/original_control.py)
