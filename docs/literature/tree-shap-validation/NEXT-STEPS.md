# Published SHAP component and remaining goal work

The current source adds native tree-path-dependent Tree SHAP and a complete
250-paper SHAP/provider source census. It does not complete the 250-paper
implementation goal. The current catalog still reports 203 scoped families
(37 native, 166 upstream), 2,079 reviewed uses and 665 pending uses across
453 named labels. No additional catalog family credit is claimed here.

The new source census identifies four recovered SHAP observations and three
separately named packages: shapmat, kernelshap and shap-hypetune. Its ten
proposed reviews have not yet been incorporated into the catalog metadata,
registry or review ledger. Preserve previous raw anchors, unreported versions,
source hashes and all existing reviews when adding the next admission stage.
The current top-level catalog verifier is `tools/literature/scran_workflow_catalog.py`.

Next work should incorporate the reviewed evidence through a tested catalog
transition, crediting only the qualified native operation. Prioritize remaining
high-impact SHAP operations using the actual paper roles: genomic DeepSHAP and
its named fork, background/interventional shapmat attribution, and R kernelshap.
Background populations, class selection, filters, genomic projection and fold
averaging must stay explicit. P240 leaves its perturbation/background choices
unreported; the native operation is an explicit user choice, not an inferred
author recipe. Retain the sklearn1.2.2 versus current shapmat dependency
constraint discrepancy. No author study or whole SHAP package is reproduced.

Native execution and saved replay require Java only. Python is optional for
exporting an already fitted supported sklearn forest. Do not re-enable local
WSL. Run Linux work on authorized native hosts or GitHub Actions. Maintain
prominent SKIP3/FAIL2 diagnostics, preserve actual study inputs and required
runtimes, and clean disposable software builds after each validated feature.
