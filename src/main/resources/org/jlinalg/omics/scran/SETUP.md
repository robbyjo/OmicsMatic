# Separate original scran setup

**Scoped original workflows:** consult the current edition-specific qualification.
Separate profiles select original scran1.28.2,1.30.2 or1.34.0, each compiled
unchanged over an explicit R4.4.3 dependency environment. These are not the
historical author environments. Execution qualification is recorded separately;
consult the project's current qualification record for the selected edition.

Use a permitted Linux x86_64 environment with30GB free and an existing
micromamba executable. Keep local WSL disabled. All paths below must be new,
absolute and disjoint. Review original GPL-3 and dependency licence notices.
Nothing is installed by exporting this setup or running an analysis request.

```text
python3 -B prepare_runtime.py --edition 1.34.0 --manager /absolute/micromamba --prefix /private/NEW-scran-runtime --build-root /private/NEW-scran-build --out /private/NEW-scran-install --install
python3 -B bind_runtime.py LOCK.json 1.34.0 /private/NEW-scran-runtime /private/NEW-scran-runtime/bin/Rscript /private/NEW-scran-binding
```

Set the same explicit edition in preparation, binding and the request. To use
1.28.2 or1.30.2, change all three selections and use new separate directories.
The original selected source is installed over the bootstrap dependency
environment's scran package, and its exact version, complete dependency
population and239 final original definitions must pass the import probe.
The older two editions require original sparseMatrixStats1.18.0 and
DelayedMatrixStats1.28.1, installed in that order from the supplied unchanged
MIT-licensed archives. Their profiles contain132 R packages; the1.34.0 profile
contains130. The complete source archives include their licence notices.
Without `--install`, preparation writes a plan only. Never install into a
shared or existing runtime, refresh an old binding or substitute another
edition. The binder inventories the entire unchanged private runtime, checks
all original ordinary functions and final S4 declarations, and binds host
libraries. Upstream overwrites one buildKNNGraph method declaration; its final
original method and declaration history are checked without patching upstream.
R also generates a standard dispatch body when an original generic declaration
supplies a plain default function. The verifier derives that effective body
using the pinned R methods syntax classifier, retains the original declaration,
and compares the exact resulting body/formals. It registers no generic and
changes no installed namespace or cache. Ordinary functions and nonstandard
generic bodies still require their exact source definitions.

Edit every path, data column, scientific option and capacity in
`request-example.json`. The input is a **trusted whole SingleCellExperiment
RDS**, with nonempty unique original feature/cell IDs. Assays must be dense or
dgCMatrix; graph reductions must be complete in-memory matrices. External
HDF5-backed payloads need separate capture and are not silently materialized.

Operations:

- `VARIANCE_HVG`: an explicit assay, optional `block_column` or numeric
  `design_columns`, model arguments and all four HVG selection options. P051
  specifies patient blocking and FDR<=0.05. Normalization is a separate step.
- `SNN_GRAPH`: `assay`, group/block fields are null; design is empty; model,
  marker and HVG objects are empty. Supply `reduced_dimension` and graph
  arguments such as `{"k":10,"type":"jaccard"}`. No second PCA is performed.
- `MARKERS`: explicit assay and `groups_column`, optional block or numeric
  design columns, and marker arguments such as `{"direction":"up"}`. Graph,
  model and HVG objects are empty and reduced dimension is null. Source
  defaults perform a t-test. Design selects a different source linear-model
  branch; the source adds group terms. Do not infer P082's unresolved matrix.

```text
java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --request REQUEST.json --out NEW_DIRECTORY
java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --verify SAVED_BUNDLE --scratch NEW_DIRECTORY
```

**Warnings / required actions:** Missing, forbidden or unqualified prerequisites
produce **SKIP3/exit3**: skip dependent analysis and supply the exact permitted
runtime or original input. Installation or analysis is not silently attempted
elsewhere. Invalid input, integrity, capacity, process or numerical failures
produce **FAIL2/exit2**: no completed result is admitted. Read WARNINGS.md,
FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json and original
process stderr; diagnose before a NEW output. Retain original data and raw
failed/partial results while diagnosing. Never patch source, subset data to
force a pass, repair identifiers/nonfinite values, infer a design, silently
change scientific settings or refresh previous identities.

Original numeric missing values remain missing and are counted. They are not
biological absence. Source nonmissing infinities or numerical/convergence
warnings prevent complete admission. Java checks complete exported identities,
numeric shape/range, available variance relations, all HVG indices and complete
graph endpoints/weights. It does not independently reconstruct trend fitting,
marker statistics, nearest-neighbour search or raw RDS decoding. Whole raw
results and original source warnings remain available.

Saved verification runs no R and requires the identical actual producing JAR;
retain that JAR. Capture hashes do not authenticate execution history. Louvain,
modularity, normalization, PCA, AUCell, cluster annotation and manual merges
retain their own methods and investigator roles. No author dataset, historical
author environment, whole paper or whole-goal completion is asserted.
