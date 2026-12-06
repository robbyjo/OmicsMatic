# OmniPath interaction analysis

OmicsMatic uses OmniPath in two ways found in the 250-paper catalog. For ligand–receptor analysis, it can rebuild an intercellular network from three resource snapshots and prepare the expressed gene pairs for Squidpy. For transcription-factor analysis, it can annotate a set of gene symbols against the global or pan-cancer collection used by oncoEnrichR. Each command writes to a fresh directory and records input and output SHA-256 hashes in `manifest.yaml`. [Paper uses and source paragraphs](SOURCE-ROLES.json)

**SKIP3 means the analysis was skipped.** Read `WARNINGS.md` and supply the missing readable input or the required Python environment. If installation is unavailable on that system, the two native Java commands can consume previously exported resource tables. **FAIL2 means the inputs or analysis failed validation.** Read the first error, check the named column, species, identifier type or collection, then use a fresh output directory. The original client also writes `runtime.log`. A completed TF-target run with no matching edges produces header-only tables.

**Mixed directed and undirected inputs need a separate check.** In the CellPhoneDB-scoped control, OmniPath 1.0.12 returned the same 483 records on mixed and undirected-only input. A directed-only run recovered 1,644 additional pairs. The packaged command preserves the original output, reports the direction counts, and writes `WARNINGS.md` for a mixed input. Filter the original interaction rows by `is_directed`, rerun each subset with the same annotations, and compare source and target identities. The full P010 academic capture contained only directed input. [Packaged warning and direction counts](DIRECTION-WARNING.json) · [Original-software comparison](P010-DIAGNOSTICS.json)

## Intercellular network and expressed gene pairs

Use the interaction table, transmitter annotations and receiver annotations from the same OmniPath release or dated retrieval. Preserve its species, category filters, licensing scope and provider names. An OmniPath resource license applies to the data from that resource. The study notebooks and the resource capture guide document the applicable queries. [OmniPath resources and licenses](https://omnipathdb.org/info) · [Client documentation](https://omnipath.readthedocs.io/en/latest/api/omnipath.interactions.import_intercell_network.html)

To obtain a new snapshot of the P010 queries, run `python tools/literature/omnipath/p010_capture.py --license academic --out capture` with the pinned environment described below. It writes `interactions.tsv`, `transmitters.tsv`, `receivers.tsv`, the original joined table and a capture receipt. Omitting `--resource` includes all resources eligible under the selected license. The optional `--resource CellPhoneDB` restricts the source. A fresh live request can differ from an archived release. [Capture script](../../../tools/literature/omnipath/p010_capture.py) · [Study data and restore instructions](P010.md) · [Verified reference generations](P010-REFERENCES.json)

The only operation requiring Python is `omnipath intercell`. On a host that permits installation, create a private environment with `python -m venv omnipath-env` and install `omnipath==1.0.12` and `pandas==2.2.3` using that environment's `python -m pip install`. Pass its interpreter path with `--python`. The packaged wrapper supplies the three previously captured provider responses to the original client's intercellular network function. This preserves the original grouping and aggregation of annotation evidence. [Validated Linux runtime and package lock](P010-RUNTIME.json)

```sh
java -jar omicsmatic.jar omnipath intercell \
  --interactions capture/interactions.tsv --transmitters capture/transmitters.tsv \
  --receivers capture/receivers.tsv --python /path/to/env/bin/python --out network-run

java -jar omicsmatic.jar omnipath ligrec --network network-run/intercell.tsv \
  --gene-means means.tsv --complex-policy min --out prepared-pairs
```

`means.tsv` contains `gene` and `mean_expression`, in the original feature order. Compute these means over the same cells and expression layer used in the intended analysis. Alternatively, supply `--expression` with genes in rows, one `gene` column and one finite numeric column per cell. For either input the native command uppercases symbols, keeps the first duplicate feature, and filters interactions to present genes. The source order of subunits resolves ties under `min`. This policy chooses the present complex subunit with the lowest mean. The `all` policy expands ordered combinations of present subunits. The first retained occurrence of a directed pair supplies its resource metadata. [Squidpy ligand–receptor preparation](https://github.com/scverse/squidpy/blob/v1.6.1/src/squidpy/gr/_ligrec.py)

| Output | Contents |
| --- | --- |
| `intercell.tsv` | Original OmniPath client network including endpoint IDs, provider roles and evidence. |
| `pairs.tsv` | Unique, ordered source and target symbols after expression-aware complex processing. |
| `pair-evidence.tsv` | Each prepared pair, its one-based input data row and the complete first contributing network record. |
| `squidpy-interactions.json` | Ready-to-use `interactions_file` for OmicsMatic's existing Squidpy `LIGREC` workflow, including source hashes. |

These files prepare the interaction resource. Cluster labels, expression values and permutation settings belong to the downstream Squidpy analysis. A resource pair alone provides no evidence that those cells communicate in a particular tissue.

## Transcription-factor target evidence

Use a released, matched interaction collection and gene database. The one-column `--genes` table has header `gene` and contains resolved symbols. For a study input with aliases or obsolete symbols, retain the original query-to-symbol resolution ledger. The interaction table requires `regulator`, `target`, `mode_of_regulation`, `interaction_sources`, `confidence_level` and `tf_target_literature_support`. The gene database supplies `symbol`, `genename` and `cancer_max_rank`. When the input has a `collection` column, the command selects its requested rows. For a single-collection export, `--collection` identifies the supplied file.

```sh
java -jar omicsmatic.jar omnipath tf-target --interactions pancancer.tsv.gz \
  --genedb genes.tsv.gz --genes resolved-query.tsv --collection pancancer \
  --min-confidence D --out regulatory-report
```

The result includes the original ordered evidence table (`tf-targets.tsv`), associations with exactly one query endpoint (`one-endpoint.tsv`) and the original network helper's display tables (`network-nodes.tsv`, `network-edges.tsv`). The confidence cutoff includes stronger grades. D accepts A through D. Direction, mode, literature support and evidence source remain explicit. The network helper starts from the first 200 ordered interactions with both endpoints in the query and displays at most 150 edges. The study's figure has separate panels for both-endpoint and one-endpoint associations. [Original annotation and graph code](https://github.com/sigven/oncoEnrichR/blob/3a42581a7fdf90ff33d955b0b8135f71217412ec/R/tf_targets.R) · [P169 paper](https://doi.org/10.1038/s41588-024-01900-w)

## Original-software and paper comparisons

The P010 notebook used Squidpy 1.6.1 on mouse thymus data. Using the authors' ligand and receptor category filters, the current academic resource capture returned 12,210 intercellular network records. On the pooled study matrix of 1,255,473 cells and 4,432 features, Java and the original Squidpy preparation agreed on all 1,284 ordered pairs under `min` and all 1,293 under `all`. Their first contributing resource rows and all evidence fields agreed. A separately captured CellPhoneDB-only reference produced 24 and 26 pairs. The historical OmniPath snapshot is unspecified. This comparison evaluates resource preparation over the full pooled feature universe. [P010 comparison and input details](P010.json) · [Study](https://doi.org/10.1038/s41586-025-09873-4)

The P169 paper used the oncoEnrichR 1.4.2.1 Galaxy wrapper. Its container identifies the 1.4.2 engine and databases. Of the 208 names in the released Figure 4 list, the original validator resolved 205. A second 406-member analysis combined the released gene and transcription-factor lists. For both inputs, the Java annotation and graph tables matched the original software in both collections. The original code and deposited inputs identify many published Figure 7 labels and edges. The authors' exact figure selection remains unavailable. [P169 original software, data and reproduction](P169.md) · [Original study](https://doi.org/10.1038/s41588-024-01900-w)
