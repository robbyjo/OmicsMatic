# Milo milestone handover

The full250-paper implementation goal remains active. The current catalog has
250 papers,453 named labels,492 providers,2744 observations,2052 reviewed uses,
692 pending uses and193 scoped families:37 native and156 upstream. There are
239 missing labels. Milo adds one scoped upstream family with a native Java
complement, four primary-role reviews and one explicitly recovered P087 use.
It earns no second native-family credit.

`milo-tools` now runs unchanged miloR1.8.1/2.0.0 whole-SCE graph, neighbourhood
counts, fixed-effect NB/QL abundance, optional aggregated markers and plots.
The native library checks complete neighbourhood membership, counts,
annotations, expression means and all four original spatial-FDR weightings.
See [guide](../../milo-tools.md) and [qualification](QUALIFICATION.json).

Validation covers20 Java tests,12 source/catalog tests, eight packaged success
cases and seven requested refusals. All eight saved bundles pass fresh native
verification on Windows and Linux; both hosts reject an altered copy and the
wrong producing JAR. Each original edition also has nine FDR edge-oracle cases.
All original simulation cells/genes remain intact, alongside the complete
authored1024-gene/1200-cell sparse controls. Existing35-dimensional controls use
k30,prop0.3 and a library covariate, retaining the original distinction between
graph/local dimensions and all dimensions in neighbour-distance FDR.

Both sparse aggregated marker controls retain raw original fits and need zero
NA/Inf assignments. Dense original controls fail with non-estimable marker
contrasts; those failures remain unreportable. No source, input identifiers,
nonfinite values or old saved identities were repaired. Earlier namespace
serialization and Windows receipt-path failures remain retained separately.
The early private control's marker_groups field was a dataframe column count;
separate witnesses record the actual three groups. Current packaged outputs
record the correct group count.

The actual qualified producer is retained at
`build/tool-audit-931/project-build-Windows-4/project-build/cli/omicsmatic-0.4.1.jar`,
231797201 bytes, SHA256
`584d40e88c1b7a7de74b98c12bc7f9361972385fbf3eb19853e0e6231f091f37`.
Use that identical JAR for saved verification. Keep all105 actual project JARs
and79 actual external scientific driver classes at their original paths;
the184-entry master is
`build/tool-audit-931/protected-producers-1/PROTECTED-PRODUCERS.json`.
Private original/failed controls, runtime bindings, logs and source snapshots
remain under `build/tool-audit-931`. They are not release assets.

The private original runtimes are
`/opt/omicsmatic-milor181-runtime-20261129-2` and
`/opt/omicsmatic-milor200-runtime-20261129-3` in
`JLinAlg-Omics-SAIGE-20261026`. Keep the failed2.0 compilation prefix and logs.
Its newer Armadillo headers required C++14, whereas the unchanged original
Milo package uses C++11; a separately declared compatible14.0.2_1 header
profile succeeds without patches. Full runtimes are immutable after binding.

The primary review snapshot records all250 original XML hashes, ten named
paragraphs and four extra named structures. It deliberately records P087 as
unadmitted at review preparation. The forward catalog admission archives the
exact preceding metadata and explicitly adds its MiloR spelling. Replay the
current state with `tools/literature/milo_workflow_catalog.py`; do not refresh
the historical pre-admission source-review snapshot against changed metadata.
All earlier scientific sources and review/catalog states remain retained.

Continue with higher-impact missing tool families and pending paper roles.
Milo GLMM, cross-species precomputed matching, complete author environments,
native model refits and whole-paper/biological validation remain separate.
P008's package edition is unreported. P085/P087 report1.8.1; P100 reports2.0.0.
Unlicensed linked P085/P100 author code was inspected without execution or
redistribution. The MIT P008 matching caller imports a precomputed table;
do not replace it with a generic Euclidean matching algorithm.

**Warnings and required actions:** Missing, forbidden or unqualified exact
prerequisites mean **SKIP3/exit3** and the dependent analysis is skipped.
Prepare a permitted private runtime using exported setup. Invalid, numerical,
rank, convergence, capacity or integrity failures mean **FAIL2/exit2**, with
no complete requested result. Preserve inputs, failures, partials and producer;
read the warnings/diagnostics and diagnose before a new attempt. Do not patch
source, subset cells/genes, repair IDs/NaN or silently change fit settings.

Cell Ranger remains excluded. MaxQuant remains runtime-skipped and pending.
Previously accepted academic terms remain in effect; do not ask again for
the same terms. Do not download/run FINEMAP while its separate license
question remains unanswered. Development literature HTML remains excluded
from Pages. No release or tag is requested.

Publication and mandatory cleanup receipts accompany the closure of this
milestone. Preserve the dirty outer checkout, persistent refs and unrelated
worktrees. Remove only verified reproducible task compiler/cache outputs;
retain original scientific inputs/results, source/download inputs, runtimes,
source ZIPs, test XMLs and all actual producers.
