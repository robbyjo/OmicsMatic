# Genomic Deep SHAP workflow

This workflow combines the original genomic DeepExplainer fork
with native Java FASTA preparation, exact dinucleotide references, observed
nucleotide projection and equal-model averaging. It preserves every declared
sequence, base, model and output. It does not train models or infer a model,
target class, reference population or historical author commit.

The explicit CPU profile uses the original AvantiShri/shap commit
`29d2ffab405619340419fc848de6b53e2ef0f00c` (version label0.29.3),
TensorFlow1.14.0, Keras2.2.4, NumPy1.16.6 and deeplift0.6.13.0. The P067
[author instructions](https://github.com/bernardo-de-almeida/DeepSTARR_embryo)
name Python3.7/TensorFlow1.14/Keras2.2.4 and the fork. The source papers do not
report this exact fork commit or Python patch. Explicit runtime profiles use
Windows Python3.7.9 or Linux Python3.7.17. Qualification records must establish
which platforms and complete controls actually passed; these version names
alone are not qualification evidence.

## Separate setup

Use a private standalone Python prefix. Export the pinned requirements,
original-source lock, worker and MIT notices without installing anything:

```text
java -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --export-preparation NEW_SETUP
```

Separately install the exported requirements with that interpreter, then prepare
the exact original Python package files with the repository's bounded source
downloader. Neither preparation command runs during analysis.

```text
PRIVATE_PYTHON -m pip install -r NEW_SETUP/reference-requirements.txt
PRIVATE_PYTHON tools/literature/shap/fetch_genomic_fork.py --lock NEW_SETUP/fork-source-lock.json --out NEW_ORIGINAL_FORK
java -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --bind-runtime ABSOLUTE_PRIVATE_PYTHON --fork-source ABSOLUTE_NEW_ORIGINAL_FORK --out NEW_BINDING
```

The binding inventories the complete declared prefix and fork except bytecode.
It covers file integrity rather than execution authenticity, host libraries or
CPU identity. The selected operation uses the original TensorFlow DeepExplainer;
the old package's optional tree C extension is not required. The complete
original Python package sources remain unchanged. A full author environment or
whole SHAP package is not reproduced. Keep local WSL disabled.

## Complete inputs and execution

Supply caller-trusted original Keras architecture JSON and self-contained HDF5
weights for every fold/replicate. Lambda/custom serialized classes and external
or soft HDF5 links are outside this profile. No model code is fetched, fitted or
silently replaced. Every model must accept the complete uniform-length
`[sequence, position, ACGT]` input and produce the same complete vector of named
outputs. Inference is selected before loading. Unsupported original graph rules
cause a skip; ordinary gradients are not silently substituted.

FASTA headers remain literal, including duplicate labels and descriptions.
ACGT letters are encoded in source channel order; case is accepted explicitly.
N is the original all-zero channel vector and is counted in the result.
Other symbols, mixed lengths and incomplete records fail. No sequence is
trimmed, padded, reverse-complemented, filtered or renamed.

For each sequence, a fresh legacy NumPy RandomState is seeded with the explicit
uint32 seed. One hundred separate original dinucleotide-shuffle calls are
reproduced in Java. The vectorized upstream `num_shufs` call is a different
random stream/traversal pattern and is not substituted. The worker compares
every generated reference against the unchanged original deeplift function.

The original fork calculates neural multipliers and hypothetical nucleotide
scores using its licensed genomic callback. Java projects every hypothetical
score through the original one-hot encoding and averages every declared
model's scores. All outputs remain on the supplied model's final-layer scale.
`P067_TEN_FOLDS` requires exactly ten models; `P138_SIX_RESULTS_PER_TISSUE`
requires exactly six. `EXPLICIT_MODELS_EQUAL_MEAN` accepts another explicit
complete model population. These names do not certify author tissue membership,
summit selection, forward-strand selection or training/checkpoint choices.

```json
{
  "schema_version": 1,
  "operation": "GENOMIC_DEEP_SHAP_DINUC100",
  "runtime": "/absolute/binding/runtime-binding.json",
  "fasta": "/absolute/sequences.fa",
  "models": [{"label": "model0", "architecture": "/absolute/model.json", "weights": "/absolute/model.h5"}],
  "output_names": ["original output0"],
  "averaging": "EXPLICIT_MODELS_EQUAL_MEAN",
  "seed": 1234,
  "capacities": {
    "maximum_input_bytes": 1073741824,
    "maximum_rows": 100000,
    "maximum_sequence_length": 1000000,
    "maximum_models": 100,
    "maximum_outputs": 1000,
    "maximum_reference_cells": 1000000000,
    "maximum_result_values": 1000000000,
    "maximum_model_values": 100000000,
    "maximum_member_bytes": 536870912,
    "maximum_capture_bytes": 2147483648,
    "maximum_files": 20000,
    "timeout_seconds": 600
  }
}
```

```text
java -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --request REQUEST.json --out NEW_RESULT
java -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --verify SAVED_RESULT
java -cp omicsmatic.jar org.jlinalg.cli.DeepShapToolsCli --replay-original SAVED_RESULT --runtime ABSOLUTE_BINDING.json --out NEW_REPLAY
```

The result captures original model/sequence inputs, exact reference tokens,
source outputs and process diagnostics. Little-endian FP64 hypothetical and
observed score means use `[output, sequence, position, ACGT]` order. Prediction
and background-mean files use `[sequence, output]` order. JSON identity records
retain every positional label. The dynamic background has a separate mean
prediction per sequence; the original callable explainer has no global
`expected_value`. Mean predictions/baselines are explicit FP64 diagnostics.

Native `--verify` uses the identical producing JAR, works after relocation
without Python and recomputes all references, projections and means from the
captured original neural outputs. It does not reexecute TensorFlow.
`--replay-original` performs a fresh complete original neural execution and
compares every numeric-file byte. Retain the original permitted runtime for
that operation. A fresh replay failure admits no replay result.

**Warnings and required actions:** read `WARNINGS.md`, `FAILURE.json`,
`source/SOURCE-FAILURE.json`, `PROCESS.json` and original stderr. Missing,
forbidden or unsupported prerequisites/methods produce **SKIP3/exit3**: skip
dependent assessment and separately provide the exact permitted prerequisites.
Invalid data, integrity, whole-population capacity, process, interruption or
numerical failure produce **FAIL2/exit2**: no completed prefix; diagnose and use
new output paths. No command installs/downloads during analysis. Existing
outputs are preserved. Process limits are periodic wall/workspace/file checks,
not OS memory/CPU quotas or complete containment of escaped children.

This original fork has no additivity gate. Residuals and per-sequence baselines
are retained for inspection; no score is repaired to force conservation. A
computational control does not establish biological correctness or reproduce a
whole author analysis. Generic neural SHAP, P065's250-region background, Akita
target/reference choices, interventional tree SHAP and R kernelshap remain
separate work. Preserve actual study inputs, producing JARs and needed runtimes;
delete disposable software test outputs after qualification/publication.

The [Windows/Linux qualification](literature/genomic-deepshap-validation/QUALIFICATION.json)
records the successful five-job CI run: 17 Java tests, four complete neural
comparisons and 14 refusal controls on each original-runtime platform, plus
both directions of portable native verification. Every neural control also
passed a fresh original replay with identical numeric-file bytes. These are
synthetic computational controls; paper-specific catalog admission remains
pending and the existing catalog totals are unchanged.

The installed private Windows prerequisite is retained for use in this
workspace. Its executable, exact fork, immutable binding and restoration
instructions are listed in
[LOCAL-RUNTIME.json](literature/genomic-deepshap-validation/LOCAL-RUNTIME.json).
Keep that bound installation unchanged. Generated builds, test runs and
duplicate downloads can be recreated from the recorded source and are removed
after publication.
