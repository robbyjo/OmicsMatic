# R046 scAutoQC comparison

The [study script](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/scripts/pyscript/qc.py#L85-L148) specifies eight QC inputs, cluster resolution 0.2, four gated metrics and three mitochondrial ceilings. Its SHA-256 is `15330d895c8fd8b45d62178a394da6d3e2b058b9122c122a56d3ba5e87974f25`. The [upstream source](https://github.com/Teichlab/sctk/blob/0bd4b25317072d5b9bddaa03a00b2d57faaa8cee/sctk/_pipeline.py) implements the Gaussian mixture and cluster vote. Follow the [runtime instructions](../../scautoqc.md) first.

From this directory, use absolute paths for Java, the JAR, the pinned Python interpreter and fresh output locations. Use Python 3.11 or later for the comparison driver.

```sh
"$QC_PYTHON" -I -B reference.py "$FIXTURE"
python3 -B verify.py --fixture "$FIXTURE" --work "$FRESH" --java "$JAVA" \
  --jar "$JAR" --python "$QC_PYTHON" --receipt "$RECEIPT"
```

The reference directly runs the original SCTK functions on two synthetic samples of 360 and 240 cells. Inputs interleave samples and deliberately reuse cell barcodes between samples. The verifier compares each cluster assignment, 3,600 binary decisions, 1,200 tiers, every cluster count and 1,200 UMAP coordinates. Coordinate tolerance is 0.00001 for the text serialization of float32 values. All decisions must agree exactly. A second comparison supplies simulated cell-type labels in reverse order, checks the review table for the 20% setting, and verifies missing-runtime behavior.

The pilot used Python 3.10.22, JDK 21 and Java 17 bytecode. All decisions and 18 cluster-setting summaries matched. The maximum absolute UMAP discrepancy was below 0.000001. The source warned that it used observed maxima when some upper bounds could not be fitted. Of the 600 synthetic cells, 127 failed cluster QC at all three ceilings. These are software checks on simulated metrics. Compatibility of the implementation with actual study samples and annotation accuracy remain untested.
