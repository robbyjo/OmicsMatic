# scDblFinder RNA doublet workflows

The exact validation scope and current catalog status are recorded in the
[qualification](literature/scdblfinder-workflow-validation/QUALIFICATION.json).
Read that record alongside the warnings and explicit parameter scope below.

The adapter calls unchanged scDblFinder 1.23.4 on a complete trusted local
SingleCellExperiment RDS with its original counts assay and metadata. It retains
the whole input and original full observed/artificial result table, thresholds,
raw RDS, TSV and warnings. Java checks exported numerical relationships.

```text
java -jar omicsmatic-0.4.1.jar scdblfinder-tools --export-setup NEW_SETUP
java -jar omicsmatic-0.4.1.jar scdblfinder-tools --request REQUEST.json --out NEW_ANALYSIS
java -jar omicsmatic-0.4.1.jar scdblfinder-tools --verify SAVED_BUNDLE --scratch NEW_VERIFICATION
```

**Missing, forbidden or unqualified prerequisites produce SKIP3/exit3 and skip
dependent analysis.** Read exported SETUP.md. Install only where permitted,
using new isolated paths and the complete exact profile. If installation is
forbidden, ask the administrator to supply it and skip analysis meanwhile.
Analysis commands never install packages or modify the bound runtime.

On Windows, run original-source analysis inside qualified Linux, for example
WSL. Direct Windows source execution receives SKIP3; native saved-result
verification remains available on Windows.

The profile has Linux x86_64 R 4.4.3, scDblFinder 1.23.4 and XGBoost 2.1.4.
It binds 131 R packages, the full private payload, loaded host libraries and all
81 original ordinary/S4 definitions. Setup requires at least 30 GB free.
The example declares 8 GiB sampled RSS and 16 GiB address space; larger complete
datasets may need more. Declare permitted capacities before analysis. Failure
never triggers automatic row selection, parameter changes or capacity increases.

Use absolute Linux paths in request-example.json. RDS is a trusted local input
format. The counts assay must be a dense matrix or dgCMatrix with finite,
nonnegative counts or expected counts and unique nonempty supplied gene/cell IDs. Fractional
expected counts are retained exactly; the adapter does not round them. The
input is not normalized, filtered, renamed or reassigned before the original
function. Existing input annotations do not establish biological correctness.

Set `clusters` to null/false for no declared clusters, true for original automatic
clustering, or an explicit original metadata-column name. Set `samples` to an
explicit original column or null. Library membership is a scientific input;
null deliberately permits one pooled source call. Do not infer a pooled rate
from a paper's total cohort size. The original split-by-sample behavior and its
recursive argument handling remain unchanged; the adapter does not repair or
expand the arguments forwarded by upstream recursive calls.

An empty `scdblfinder_arguments` object retains original scientific defaults.
Supported typed options pass unchanged to the original function. The current
scope is RNA `score="xgb"`, `processing="default"`, `multiSampleMode="split"`,
`metric="logloss"`, original thresholding and no feature aggregation. Alternate
classifier/processing modes, callback functions, known-doublet inputs and ATAC
operations require separate qualification. `returnType="table"` is controlled
only to retain the whole original result, including artificial rows. All input
cells must remain represented. Effective arguments and original default
expressions are retained alongside the original source definitions.

Original artificial-doublet row names can recur across sample libraries. They
remain unchanged. Source sample groups and model-row positions identify those
rows; the supplied observed-cell IDs remain unique. The retained first split
control exposed 1,490 reused artificial names across two samples in a complete
3,502-row original result. The adapter's earlier global uniqueness assumption
was refused; that raw result remains retained. See the
[finding](literature/scdblfinder-workflow-validation/ARTIFICIAL-ID-FINDING.json).

`cell-results.csv` contains every original input cell in its original order,
its source score/class and the optional explicit score-criterion mask. It
never removes cells. `score_criterion.mode="NONE"` reports `not_requested`.
`KEEP_BELOW` uses score < threshold; `EXCLUDE_ABOVE` retains equality. The original
classifier uses score > its original fitted threshold, while its FNR/FDR/FPR
diagnostics use score >= threshold. These distinctions are preserved.

The observed/artificial FNR/FDR/FPR diagnostics are not biological error-rate
estimates. Java checks their arithmetic, original strict class comparisons,
complete cell identity/coverage, sample-weighted rate summaries and available
cluster-pair expectations. The weighted rate and cluster summaries do not
reconstruct the original threshold optimizer. Java does not independently
train XGBoost, reconstruct fitted forests or decode raw RDS. The original table
return does not contain its fitted XGBoost forests. Capture hashes establish
saved-byte consistency, not authenticated execution history. Saved verification
requires the identical retained actual producing JAR and does not rerun R.

**Invalid data, numerical/convergence warnings, nonfinite critical output,
capacity or integrity failures produce FAIL2/exit2 and no complete result.**
Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json,
effective-arguments.json and process stderr. Preserve complete inputs, original
raw/partial/failed outputs, runtime and producing JAR. Diagnose before a NEW
output. Do not patch upstream, select external input subsets, repair IDs or
nonfinite values, change scientific settings silently or refresh old identities.

The three paper contexts remain distinct: P046 reports 1.23.4 and score < 0.3;
P049 reports cluster-based detection, 0.8% per 1,000 nuclei and score > 0.5
exclusion; P228 reports doublet removal before SCTransform/Harmony without a
version or cutoff. Exact commands and sample assignments remain unreported.
No Cell Ranger/CellBender stage, downstream normalization/integration, biological
annotation, author dataset or whole paper is reproduced by this integration.
