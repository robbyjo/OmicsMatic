# Milo neighbourhood analysis

`milo-tools` runs unchanged miloR1.8.1 or2.0.0 on a complete trusted local
SingleCellExperiment RDS. It supports neighbourhood graphs/counts, additive
fixed-effect differential abundance, optional sample-aggregated logcounts
group markers and plots. Native Java independently checks every neighbourhood,
sample count, annotation, expression mean and all four spatial FDR weightings.

Export setup and edit its request example with explicit absolute paths:

```text
java -jar PRODUCING.jar milo-tools --export-setup NEW_SETUP
java -jar PRODUCING.jar milo-tools --request REQUEST.json --out NEW_ANALYSIS
java -jar PRODUCING.jar milo-tools --verify SAVED_BUNDLE --scratch NEW_VERIFICATION
```

Original execution requires Linux x86_64 and an existing qualified private
runtime. Setup includes exact dependency URLs/builds, unchanged official
source archives, R package profiles and a binder. Follow `SETUP.md`; download
and install only where permitted, in an isolated prefix. Setup export and
binding do not install anything. Saved native verification supports Windows
and Linux and requires the identical retained producing JAR.

Provide existing logcounts, complete unique gene/cell names and explicit
sample, annotation and design metadata. Factor levels/order are retained.
The command never attaches missing metadata, normalizes expression or selects
an external input subset. Select original PCA or an existing named embedding.
Graph/local distances use the declared dimensions; original neighbour-distance
FDR uses all embedding columns. `proportion` selects original candidate centres.
With UMAP computation disabled, an existing two-dimensional UMAP is required.

`GRAPH_DA_MARKERS` uses the declared annotation as neighbourhood groups,
aggregates by sample and retains the original detected-gene covariate.
Original source can assign NA adjusted P to1 and infinite logFC to0. A retained
raw-leaf witness checks this path and withholds completion if those assignments
were needed. Dense aggregated inputs can produce a constant covariate and
non-estimable contrasts. The command preserves those failures.

**Warnings and required actions:** **SKIP3/exit3** means exact prerequisites
are missing, forbidden or unqualified: skip the dependent analysis and prepare
a permitted exact runtime using the exported setup. **FAIL2/exit2** means no
complete requested result: read `WARNINGS.md`, `FAILURE.json`,
`bundle/SOURCE-FAILURE.json`, stage diagnostics and process stderr. Preserve
inputs, runtime, producer and all partial/failed outputs. Diagnose before a
new attempt; do not patch source, drop cells/genes, repair identifiers/NaN/Inf,
silently change settings or refresh saved identities.

Native numeric capacities bound the declared arrays/operations, not total
JVM heap or string/map storage. The original process has separate explicit
time, address-space, RSS, thread/process and output limits. Capacity failures
withhold completion. Budget sufficient JVM heap for complete native auditing.

Java does not independently refit PCA, UMAP, NB/QL or marker models, decode RDS
or compare plot pixels. GLMM, cross-species matching, biological accuracy,
complete author environments and whole-paper reproduction remain separate.
Saved verification checks byte consistency and native arithmetic; it does not
authenticate execution history or protect against coordinated fabrication.

The [primary source review](literature/milo-reviewed-source-audit/ROLES.json)
records four paper roles, including the explicitly recovered P087 MiloR
spelling. Preparing those reviews alone adds no catalog/runtime credit.
