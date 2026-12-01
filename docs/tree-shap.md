# Native tree-path-dependent SHAP

The Java library and standalone `TreeShapToolsCli` compute tree-path-dependent
Tree SHAP from complete prepared tree ensembles. Native execution requires
Java17 or newer. It does not require Python, sklearn, SHAP, an installer or a
container runtime. Every declared observation, feature, output and tree remains
in the calculation. Results contain signed attributions, expected values,
predictions, mean absolute attributions and additivity residuals.

**Choose the attribution game explicitly.** This implementation uses supplied
node covers to integrate unknown features. An interventional background game,
neural DeepExplainer/DeepSHAP, genomic hypothetical-score projection and R
`kernelshap` require their corresponding operations. A request for one of those
methods produces `SKIP3`/exit3 here. It never changes the requested method to
make an analysis run.

**Warnings and required actions:** missing inputs or unsupported methods/formats
produce `SKIP3`/exit3: skip dependent assessment and supply the exact prepared
inputs or the appropriate upstream method. Invalid data, changed integrity,
exceeded complete-population capacities, interruption or numerical failure
produce `FAIL2`/exit2. Read `WARNINGS.md` and `FAILURE.json`, diagnose the cause
and use a new output directory. No truncated result is admitted. Existing
directories and original inputs are preserved.

## Model preparation

The mathematical core is `org.jlinalg.omics.ml.TreeShap`. Its immutable
`Tree` and `Ensemble` classes also accept arrays directly in a Java application.
The complete original SHAP MIT notice is packaged alongside the preparation
sources. Export those small files without installing or running anything:

```text
java -cp omicsmatic.jar org.jlinalg.cli.TreeShapToolsCli --export-preparation NEW_DIRECTORY
```

In a separately prepared Python3.10 environment with the exported dependency
requirements, export an already fitted sklearn random forest:

```python
from export_prepared_tree import export_model
export_model(fitted_forest, original_feature_names, 'new-model.json')
```

The helper uses explicit SHAP0.42.1 and sklearn1.2.2 or1.3.0. It accepts the
fitted object already present in the caller's session; it does not deserialize,
train or download a model. It initializes the original path-dependent explainer
without a background matrix and exports every tree, leaf vector, threshold,
default child and node cover. Fitted feature names/order must match. Output
names retain class positions and labels, or regression-output positions.
The helper refuses an existing output file. Python is needed for this optional
sklearn export, while the subsequent Java calculation and replay are native.
The exported requirements select the1.2.2 reference environment; use the
separately selected1.3.0 environment for a model from that edition.

The prepared JSON format is `SHAP_0.42.1_PREPARED_TREES`; its fields are
`schema_version`, `format`, `input_precision`, `source_model_label`,
`feature_names`, `output_names`, `base_offset` and `trees`. Each tree contains
`children_left`, `children_right`, `children_default`, `features`, `thresholds`,
`node_sample_weight` and `values`. Leaves use child index `-1`. Thresholds, covers,
offsets and model outputs must be finite. Tree graphs must be complete and
acyclic, with consistent nonnegative parent/child covers. Path-dependent
execution requires positive cover for every leaf. No cover smoothing occurs.

Internal expectations are initialized from the original leaves and child
covers, as in SHAP0.42.1. Caller arrays and input files are retained unchanged.
Threshold routing follows the original compiled `<=` comparison. Input
precision is explicit: sklearn forests normally select float32. Explicit NaN
features follow the stored default branch; infinities and float32 overflows
remain IEEE values. These SHAP routing semantics do not certify that an
underlying sklearn prediction API accepts nonfinite observations. The report
counts these cells and retains warnings rather than imputing or clipping them.

## Complete observations and request

Observation JSON has the following schema. Names and ordering must match the
prepared model exactly. Duplicate labels are retained by position. Explicit
`"NaN"`, `"Infinity"` and `"-Infinity"` strings are permitted only as feature
values, not as model parameters.

```json
{
  "schema_version": 1,
  "feature_names": ["feature_0", "feature_1"],
  "row_ids": ["sample_0", "sample_1"],
  "values": [[0.1, 0.2], [0.3, 0.4]]
}
```

Use explicit normalized absolute paths and capacities covering the entire
calculation. These bounds are not operating-system memory or CPU quotas.

```json
{
  "schema_version": 1,
  "operation": "NATIVE_TREE_PATH_DEPENDENT",
  "model": "/absolute/model.json",
  "observations": "/absolute/observations.json",
  "capacities": {
    "maximum_json_bytes": 134217728,
    "maximum_rows": 100000,
    "maximum_features": 10000,
    "maximum_outputs": 100,
    "maximum_trees": 10000,
    "maximum_depth": 512,
    "maximum_nodes": 10000000,
    "maximum_result_values": 100000000,
    "maximum_node_visits": 100000000000
  }
}
```

```text
java -cp omicsmatic.jar org.jlinalg.cli.TreeShapToolsCli --request request.json --out NEW_DIRECTORY
java -cp omicsmatic.jar org.jlinalg.cli.TreeShapToolsCli --verify SAVED_DIRECTORY
```

The output captures complete request/model/observation files and stores
`attributions.json`. `COMPLETED.json` is finalized atomically after semantic
replay. Require successful `--verify` before downstream use; replay recomputes
all values from captured inputs and works after relocation without original
producer paths or Python. Resigning an altered output hash cannot replace
semantic replay. Retain the actual producing JAR with user study results.
Hashes establish integrity, not authenticity.

Attributions retain the prepared output scale and every output vector. A
classifier's probability output must not be relabelled as log odds. Mean
absolute values summarize all supplied rows; no correctness, case-only or
zero-feature filter is inferred. Feature attribution does not establish a
causal or biological effect.

## Paper roles and validation scope

The full250-paper source census identifies seven SHAP-method papers and three
separately named packages across eight relevant papers. Four SHAP observations
were absent from the earlier name matcher. The primary-source review preserves
genomic DeepSHAP fork identities,100 shuffled references and fold/replicate
averaging, the separate250-region neural background, and R kernelshap's500
test/250 background participants. R kernelshap is not attributed to Python SHAP.

P240 names TreeExplainer for random-forest enrolment models but leaves the
background and perturbation mode unstated. This explicit native profile does
not infer those author choices. P148 uses shapmat; its current source supplies
`data=X` to TreeExplainer and performs separate class/filter/PCA/clustering
steps. Its reported sklearn1.2.2 also differs from the current wrapper's^1.3.0
constraint. That workflow and the neural/R operations remain separate work.

Validation uses seven complete synthetic software controls, including weighted
binary forests, multiclass and multi-output models, repeated-feature paths,
stumps, equality/float32 boundaries, missing/infinite features and a342-row,
37-feature forest. All29,172 expected/prediction/attribution/mean values were
compared with original SHAP0.42.1. An independent complete-coalition oracle also
checked every row of the six smaller cases. These are computational controls,
not author data or biological validation. See the qualification records for
actual tested platforms, source identities, errors and remaining limitations.
