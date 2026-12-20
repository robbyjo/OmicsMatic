# UMAP paper-use audit

**UMAP in Java.** Use [the native engine](literature/umap-native.md) for numeric matrices and weighted graphs, including BBKNN output. Check the [47 uses in 46 current papers](literature/umap-native-papers.tsv) before fitting a new layout. The Python adapter remains the default. The catalog counts UMAP once.

The 250-paper cohort contains 47 observed UMAP paper uses. This audit adds individual source reviews for the remaining 46, checking their complete frozen article XML, primary Methods anchors and 64 supporting pointers. Five newly reviewed uses explicitly report a UMAP release. Host versions are kept separate from embedding-engine versions.

The existing project implementation remains the scoped `umap-learn==0.5.12` adapter in `CellEmbeddingCli` for supplied PCA coordinates. This audit adds no implementation family, runtime qualification or paper-tool observation. It does not establish reproduction of author-specific coordinates or whole papers.

| Source use | Distinction retained |
|---|---|
| Genomic population structure | MDS or projected genetic-PC inputs differ from expression matrices; HDBSCAN and ancestry assignment are separate. |
| scRNA-seq and spatial expression | Normalization, integration, neighbour graphs, annotation and UMAP fitting are separate operations. |
| ATAC and multimodal layouts | LSI dimensions, supplied WNN/BBKNN graphs and PAGA initializers cannot be replaced by a generic matrix-only fit. |
| Methylome and network layouts | CpG profiles, repeated reference sampling and co-expression TOM inputs are distinct from cell-expression layouts. |
| FlowJo and proteomic workflows | Cytometry plugins, imaging-protein matrices and transcriptomic hosts have different inputs and settings. |
| Reused or consumed coordinates | Atlas reference coordinates, clone overlays, velocity overlays, density estimation and trajectory-tree inputs do not each establish a fresh UMAP fit. |
| UMAT maturation analysis | Source-named age-supervised neighbour restrictions remain explicit; UMAT is not silently renamed or substituted with standard UMAP. |
| UMAP mappability tracks | P053's genomic mappability scores are a distinct named source/data candidate, excluded from manifold-embedding claims and retained for separate catalog expansion. |

Source-specific issues remain visible. P096 states a Seurat 2.0/SCTransform combination and an ambiguous “40 dimensions” description. P123 gives the `scanpy.pp.harmony_integrate` spelling. P165 describes a “UMAP dimension of 0.5.” These are recorded as author statements, without inventing corrected settings or package recipes. P195's distance expression is retained as `0.5 − similarity`.

Read the paper-specific summaries and scope notes in the catalog, the [source qualification](literature/umap-source-review/QUALIFICATION.json), and the [role coverage](literature/omics-2023-2026/umap-source-role-coverage.json). Original article excerpts remain in the private source cache; public records contain paraphrases, source identities and pointers.

**Warnings and required actions:** A reviewed use is not full paper reproduction. Supply the original representation, graph, host/version and settings when that workflow is required. Preserve source ambiguities and do not assign model/clustering parameters to the embedding. Missing exact permitted prerequisites must skip dependent analysis with SKIP3; input, source, numerical, integrity or capacity failures admit no complete result and retain FAIL2 evidence. The overall toolbox goal remains open.
