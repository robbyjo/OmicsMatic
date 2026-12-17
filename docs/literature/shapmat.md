# SHAPMAT subgroup analysis

[Shiba et al., P148](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553305/) report k-means clustering of SHAP attributions, an assessment of within-cluster sums of squares (WCSS) and four groups. Their Methods link the [SHAPMAT project](https://github.com/ryzary/shapmat) without identifying a release or the ambient random state for the elbow plot. The paper specifies scikit-learn 1.2.2 in the classifier section. The computational comparison here uses that version with [SHAPMAT 0.1.5](https://pypi.org/project/shapmat/). The three relevant Python modules in this MIT-licensed wheel match the linked repository at commit `a97cc80212b84ef916446ab60356f4e0944e50d5`.

The Java command starts with a prepared attribution matrix for a single model output. Other software, such as the existing Tree SHAP command, can supply the signed contributions. Check the output class, feature order, units and sample labels before combining tables. Exclude the intercept, baseline prediction and other metadata. The command performs no model fitting for prediction, cohort selection, clinical validation or interpretation of subgroup identities.

## Run in Java

```sh
java -jar "$JAR" shapmat cluster --input attributions.tsv --clusters 4 \
  --scale false --elbow-seed 0 --out groups
```

Use a UTF-8 tab-separated file. The first two columns are `sample` (unique text) and `case` (exactly `0` or `1`). Supply at least two named, finite numeric feature columns. This small example illustrates the format. Run it with `--clusters 2 --elbow false` because the package's full elbow curve requires ten cases.

```tsv
sample	case	scoreA	scoreB
s01	1	-4	0
s02	1	-3	1
s03	0	20	-1
s04	1	2	0
s05	1	3	1
```

1. [customPCA](https://github.com/ryzary/shapmat/blob/a97cc80212b84ef916446ab60356f4e0944e50d5/shapmat/PCA.py) fits two components across **all rows**, including controls. The default centers each feature. `--scale true` additionally standardizes by the population standard deviation. Java uses the scikit-learn 1.2.2 automatic full or randomized SVD rule, with random state 0. `scores.tsv` preserves every sample in input order. `variance.tsv` reports the variance ratios and their cumulative sum after rounding each ratio to three decimal places.
2. [shap_clustering](https://github.com/ryzary/shapmat/blob/a97cc80212b84ef916446ab60356f4e0944e50d5/shapmat/clustering.py) retains cases in their supplied order and clusters PC1 and PC2. The final [k-means fit](https://scikit-learn.org/1.2/modules/generated/sklearn.cluster.KMeans.html) uses k-means++, ten starts, random state 0, a 1,000-iteration limit and Lloyd updates. `clusters.tsv` contains the case scores with one-based cluster numbers. The manifest records the final fit's WCSS. Four groups are the study-based default. Set `--clusters` explicitly for another analysis.
3. [plot_elbow_method](https://github.com/ryzary/shapmat/blob/a97cc80212b84ef916446ab60356f4e0944e50d5/shapmat/clustering_plot.py) uses a separate series of fits for k from 1 to 10 with `n_init="auto"` (one k-means++ start here) and a 300-iteration limit. `elbow.tsv` contains the numerical plot data. The Python helper consumes the ambient NumPy random stream. Java starts this stream with the recorded `--elbow-seed`, default 0. Its WCSS at the selected k may differ from the ten-start result. The command does not select k automatically.

**Check `WARNINGS.md` before use.** SVD signs and cluster assignments may change near numerical ties. Cluster numbers are local to each fit and cannot establish a clinical identity or correspondence between cohorts. **SKIP3** means the attribution file is unavailable. Restore the file and rerun with a fresh output path. **FAIL2** reports invalid options, data or numerical failure. Check identifiers, finite scores, nonconstant features and the number of distinct case projections. The Java implementation stops on empty clusters instead of relocating centers or returning fewer groups. Reduce k where justified or use `--elbow false` for a smaller cohort. Remove `--elbow-seed` when omitting the curve.

## Compare with the original package

Java analysis requires no Python installation. The [comparison](shapmat/verify.py) uses an isolated Python 3.11 environment with the [reference dependencies](shapmat/requirements.txt). The published 0.1.5 wheel SHA-256 is `91760b71eeaeb8cb98d328cac41c060b62ef0e7c0414bc36ef1bd6ad952eb3ce`. The verifier checks the three installed module hashes before calling the original functions.

```sh
"$PYTHON" -m pip install -r docs/literature/shapmat/requirements.txt
"$PYTHON" -I -B docs/literature/shapmat/verify.py --java java --jar "$JAR" --out comparison.json
```

Four synthetic signed matrices cover full SVD, optional scaling and both tall and wide randomized SVD paths. The verifier checks the exact order and one-based assignments of 527 cases among 703 rows. It compares the two projections, variance statistics and all 40 WCSS values read from the original plots at absolute and relative tolerances of 1e-9. A noninteractive Matplotlib backend may print a display warning while retaining the curve for verification. This checks software behavior on synthetic data. The study's subjects and outcomes were never inputs.
