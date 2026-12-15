# Native Harmony-PyTorch comparison

`harmony-pytorch integrate` starts from a supplied cell-by-component coordinate table and one or more batch fields. It returns corrected coordinates in the input cell order. The CPU workflow follows the shared 0.1.7 and 0.1.8 algorithm. Both releases cast coordinates to float32 and combine multiple batch fields into one comma-joined categorical value per cell. [0.1.7 source distribution](https://pypi.org/project/harmony-pytorch/0.1.7/#files) · [0.1.8 source distribution](https://pypi.org/project/harmony-pytorch/0.1.8/#files)

The algorithm normalizes each cell’s coordinates, runs ten KMeans++ starts on the normalized input, then alternates soft cluster assignment and batch-specific ridge correction. Each correction uses the original input coordinates. Cluster reassignment shuffles cells before splitting them into blocks. The number of clusters defaults to the smaller of 100 and the integer part of the cell count divided by 30. Small inputs can require explicit values for the cluster count and block proportion.

## Reproducing the comparisons

Run the source-based tests in a checkout with the project’s Gradle dependencies available.

```shell
./gradlew test --tests org.jlinalg.cli.HarmonyPytorchNativeTest
```

The CPU comparisons covered seven deterministic coordinate matrices and parameter combinations. These include the default fit, both ridge-correction methods, damped diversity penalties, fractional and full-size blocks, joint batches, a single cluster and a run that reached the inner iteration limit. Both upstream package editions were tested with scikit-learn 1.2.2 and 1.3.2. The 0.1.7 comparison was also repeated with popV’s pinned scikit-learn 0.24.2. Across 35 fits, all 14,515 corrected coordinates agreed within 0.0000032. The original and Java implementations agreed on every outer iteration count and convergence status. [Regression inputs and original-coordinate checks](../../../src/test/java/org/jlinalg/cli/HarmonyPytorchNativeTest.java)

The scikit-learn version affects reproducibility even with the same seed. Use `--kmeans-profile legacy` for the checked 1.2.2 initialization and `--kmeans-profile weighted` for 1.3.2. The former draws the first centre with an integer sampler. The latter uses a probability-weighted draw, which also changes subsequent shuffles. On the 74-cell regression, the same seed produced three outer iterations with 1.2.2 and one with 1.3.2. [1.2.2 initialization](https://github.com/scikit-learn/scikit-learn/blob/1.2.2/sklearn/cluster/_kmeans.py) · [1.3.2 initialization](https://github.com/scikit-learn/scikit-learn/blob/1.3.2/sklearn/cluster/_kmeans.py)

The legacy profile uses Lloyd iterations. Scikit-learn 0.24.2 shares its integer first-centre sampler but defaults to Elkan iterations for more than one cluster and chooses the restart with the lowest inertia. Exact distance ties, tied restart solutions and floating-point order near a stopping threshold can change the fitted coordinates. For replication that depends on the original clustering library or GPU backend, supply the matching runtime to the original command. [0.24.2 initializer and solver](https://github.com/scikit-learn/scikit-learn/blob/0.24.2/sklearn/cluster/_kmeans.py#L815-L831)
