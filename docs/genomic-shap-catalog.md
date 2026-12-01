# SHAP catalog: native tree and original genomic operations

The existing SHAP family has two qualified operations: native Java
tree-path-dependent attribution and the original genomic DeepExplainer fork.
The catalog still has 250 papers, 456 named labels, 495 providers, 2,751
observations, 2,089 reviewed uses and 662 pending uses. Its 204 scoped families
remain 38 native and 166 upstream. Extending SHAP earns no additional family,
observation or review credit.

The genomic workflow uses the pinned original AvantiShri fork, TensorFlow 1.14,
Keras 2.2.4 and 100 repeated dinucleotide-shuffled references for every sequence.
Java generates the references, projects hypothetical scores onto the original
one-hot sequence and averages the complete supplied model population. See
[commands, formats and prerequisites](genomic-deep-shap.md) and the
[Windows/Linux qualification](literature/genomic-deepshap-validation/QUALIFICATION.json).

| Paper | Current availability | Remaining work |
| --- | --- | --- |
| P067 | Original genomic workflow, exactly ten model results | Supply complete permitted checkpoints and FASTA; verify original target/input preparation. The selected commit and runtime are explicit profiles, not inferred reported versions. |
| P138 | Original genomic workflow, exactly six results for an explicit tissue request | Supply complete permitted models and forward-strand held-out summit FASTA; verify tissue/summit membership. Seed and selected runtime remain explicit choices. |
| P240 | Native tree-path-dependent attribution by explicit user choice | Original background/perturbation settings and model training remain unreported. |
| P003 | Akita DeepSHAP interpretation remains pending | Exact target, references, neural model and author operation. |
| P065 | The 250-genomic-region DeepExplainer background remains pending | Original model/runtime and background regions; 100 shuffled references do not substitute for this method. |
| P148 | Background/shapmat workflow remains pending | Attribution game, classes/filtering, PCA and clustering; retain the reported sklearn dependency discrepancy. |
| P191 | R kernelshap remains pending | Original fitted model, 500 test participants and 250 background participants with ancestry rules. |
| P023 | shap-hypetune feature selection remains pending | Original BoostRFE/XGBoost training and search workflow. |

Each Windows/Linux original-runtime profile passed four complete synthetic
neural comparisons: 578,544 original and 241,872 native values, with no rows,
models, output classes or bases omitted. All four fresh original replays
matched every numeric-file byte. Each platform also passed 14 real refusal
controls, including an owned worker timeout and resealed-output tampering.
Both opposite-platform native verifications succeeded without the original
producer's Python, fork or input paths. The separate Java suite passed all
17 tests on Windows and Linux. These controls qualify the declared operation;
they do not validate biological results, author checkpoint membership or a
whole author recipe. The original fork has no additivity gate; retained
residuals are diagnostics and scores are never repaired.

Every preceding review byte, raw extraction field and unrelated provider/use
is preserved. The prior catalog is reconstructed from its already retained
source and archive; this extension creates no duplicate metadata archive.
Earlier notices are collapsed behind a history control, and source-review
notes remain labelled as history. Current actions stay visible. The
current verifier is:

```text
python -B tools/literature/genomic_shap_workflow_catalog.py
```

**Warnings and required actions:** separately provide and bind permitted exact
prerequisites. Analysis never installs or downloads. Missing, forbidden or
unsupported prerequisites/models/operators produce **SKIP3/exit3**: skip the
dependent assessment and provide the supported original profile. Invalid data,
integrity, whole-population capacity, process, interruption or numerical
failure produce **FAIL2/exit2**: no completed prefix. Read `WARNINGS.md`,
`FAILURE.json`, `source/SOURCE-FAILURE.json`, `PROCESS.json` and stderr; diagnose
and retry new paths. Require successful native `--verify`; it recomputes
references, projections and means from captured original neural outputs.
`--replay-original` reexecutes TensorFlow. Preserve the identical producing JAR
with actual studies and retain required runtimes. Keep local WSL disabled,
Cell Ranger/ARC excluded and MaxQuant pending. The full 250-paper implementation
goal remains open.
