# Check PhenoGraph 1.5.7 on synthetic data

Use [the command guide](../../phenograph.md) for input conventions. These checks exercise prepared PC matrices. They use no R008 participant data. The [R008 notebook](https://github.com/tznaung/NSCLC_SpatialOmics/blob/7cb78392967696fc5a6ec44d05e687a11052f94f/scripts/PCF_Celltyping.ipynb) SHA-256 at the reviewed commit is `03294a354519e5f9932edb73a83c36f279cfb499540e93db4a914cb19a492245`.

## Installation and commands

Use an isolated Python 3.11 environment with an appropriate executable for the current OS. The original Louvain binaries must be runnable for the sweep. The validation used Windows x64, Python 3.11.18 and Java 21 with Java 17 bytecode. Start in this directory. Set PYTHON to the environment’s interpreter, JAVA to the Java executable and JAR to the built package. Use fresh reference and check directories and leave Python assertions enabled.

```sh
"$PYTHON" -m pip install PhenoGraph==1.5.7 numpy==1.26.4 scipy==1.11.4 scikit-learn==1.3.2 leidenalg==0.10.2 igraph==0.11.8
"$PYTHON" -I -B -X utf8 verify.py --reference direct --make-reference
"$PYTHON" -I -B -X utf8 verify.py --reference direct --java "$JAVA" --jar "$JAR" --work check --receipt comparison.json
```

The first verifier invocation calls the original Python package directly, storing fixtures and independent results. Reuse the same reference directory and Python environment for the second invocation. The synthetic whole-sample data contain 422 observations with 18 coordinates in eight separated subpopulations nested within four groups. A second dataset has 179 observations and five coordinates. The test specifies seed 24 for Leiden. Neither the seed nor the numerical dependency versions are asserted to be those originally installed by the study.

## Checks and limits

The verifier compares sparse graph weights and indices by canonical CSR hash, all cell assignments by adjusted Rand agreement, connected components, cluster and outlier counts, modularity and row order. It also compares all 361 entries of the Java adjusted Rand matrix directly with scikit-learn to absolute tolerance 1e−12. It repeats the comparison using the standalone Java operation and checks codes 3 and 2 for a missing interpreter and an unsupported Louvain seed.

For seeded Leiden the verifier requires exact assignments and modularity within 1e−12. For the stochastic Louvain sweep the fixture requires identical graph data, adjusted Rand agreement above 0.90 and absolute Q differences below 0.01. These are regression checks for the deliberately separated synthetic groups. The receipt records every sweep difference in partition or Q beyond 1e−12. Inspect any such differences before claiming agreement.

In the local pilot all 21 graph comparisons matched, covering 260,702 stored edges and 8,619 assignments across the three presets. Minimum adjusted Rand agreement with the direct fits was 1.0. Maximum absolute errors in Q and the adjusted Rand matrix were both zero. The Java tests separately cover −1 labels, degenerate partitions, negative agreement and counts whose products exceed 64-bit integer range. The comparison uses one worker for the primary algorithm and one worker for the upstream label sort. Parallel scheduling, different prepared PCs or different dependency versions may change results.
