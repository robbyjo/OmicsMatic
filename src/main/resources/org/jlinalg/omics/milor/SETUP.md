# Original Milo setup

Setup export installs nothing. Original execution requires Linux x86_64, Java17+
and a private R runtime matching the selected edition in `LOCK.json`. Native
saved verification also supports Windows. Use only trusted local RDS inputs.

First inspect existing runtimes. If none match, use an allowed package manager
and an isolated prefix/cache. The explicit dependency files preserve the exact
resolved package URLs/builds used for these project profiles; they omit Milo.
They are project dependency profiles, not complete author environments.
Do not modify a shared R library or another analysis runtime.

For example, with an existing permitted micromamba on Linux:

```sh
MILO_RUNTIME=/absolute/private/milor181
MILO_CACHE=/absolute/private/milo-package-cache
CONDA_PKGS_DIRS="$MILO_CACHE" micromamba create -y -p "$MILO_RUNTIME" --file dependencies-1.8.1-explicit.txt
micromamba run -p "$MILO_RUNTIME" R CMD INSTALL --library="$MILO_RUNTIME/lib/R/library" miloR_1.8.1.tar.gz
python3 -B bind_runtime.py LOCK.json 1.8.1 "$MILO_RUNTIME" "$MILO_RUNTIME/bin/Rscript" /absolute/new-binding
```

For2.0.0 select its explicit file/archive and a separate prefix. The original
package uses C++11. This profile pins RcppArmadillo14.0.2_1; newer Armadillo15
requires C++14 and fails the unchanged original source build. Keep failed
compilation logs and use compatible declared dependencies; never patch the
original Makevars or override its scientific source to obtain a pass.

The binder checks all installed R package versions and original Milo ordinary
function formals/AST, then inventories the full runtime and host libraries.
It never installs software or refreshes an old binding. Read `probe.stderr`
and use a new binding directory after diagnosing a failed probe. Do not
refresh an old saved identity to force verification to pass.

Edit `request-example.json` with absolute paths and explicit metadata/design.
Provide an SCE containing existing logcounts, unique nonempty cell/gene names,
sample labels, annotation and every design column. Preserve factor levels and
sample identity. `PCA` requests original scater PCA; `EXISTING` uses the named
embedding. No expression normalization or metadata attachment is inferred.
With `run_umap=false`, provide an existing finite two-dimensional UMAP.

```sh
java -jar /absolute/producing.jar milo-tools --request /absolute/request.json --out /absolute/new-analysis
java -jar /absolute/producing.jar milo-tools --verify /absolute/new-analysis/bundle --scratch /absolute/new-verification
```

`GRAPH_DA` requests graph, neighbourhood sampling/counting, fixed-effect
NB/QL abundance, annotations, expression means, all four source FDR weightings
and plots. `GRAPH_DA_MARKERS` additionally requests original group markers,
grouped by the declared annotation with sample aggregation, logcounts and the
original detected-gene covariate. These are explicit control choices; they do
not infer paper-specific groups, filtering, covariates or matching.

**Warnings and required actions:** Missing, forbidden or unqualified exact
prerequisites produce **SKIP3/exit3**: skip dependent analysis, prepare a
permitted exact runtime or use saved native verification. Invalid/integrity,
capacity, rank-deficiency, convergence or nonfinite failures produce
**FAIL2/exit2** with no complete requested result. Read `WARNINGS.md`,
`FAILURE.json`, `bundle/SOURCE-FAILURE.json`, stage diagnostics and stderr.
Preserve original inputs, all partial/failed outputs and the producing JAR;
diagnose before a new attempt. Do not patch source, drop input cells/genes,
rename identifiers, repair NaN/Inf or silently change fit settings.

Original marker code assigns NA adjusted P to1 and infinite logFC to0. The
workflow discloses this and retains/checks raw original leaves; it refuses a
complete result when those assignments were needed. Constant detected-gene
covariates in dense aggregated inputs may make the original contrast
non-estimable. Disabling that covariate is not an automatic remedy.

The native audit does not independently refit PCA/UMAP, NB/QL or marker models,
decode RDS or verify plot pixels. GLMM, cross-species matching, exact author
environments, biological accuracy and whole-paper reproduction remain separate.
Keep the identical actual producing JAR at its producing path. Saved checks
establish byte consistency/native arithmetic, not authentic execution history.
