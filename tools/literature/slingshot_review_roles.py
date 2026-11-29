"""Primary trajectory roles and separately reviewed Azimuth disambiguation."""
ROLES={
 'slingshot':{
  'P008':dict(paragraphs=[80],primary=80,reported_version=None,
   usage='Inferred lineages from coelomic epithelium during Mullerian-duct emergence at6-8 post-conception weeks, then supplied cell pseudotimes and three-lineage weights to separate tradeSeq gene-expression testing.',
   caution='The named primary text gives no Slingshot edition, fitting representation, complete command or root-cluster identifiers. It attributes both along-lineage and between-lineage expression changes to tradeSeq associationTest; preserve that reported wording without certifying the separate downstream test semantics. Do not infer Slingshot arguments from adjacent CellTypist, Harmony or organoid workflows.',
   operations=['lineage reconstruction','cell pseudotime','three-lineage weighted assignments','separate tradeSeq input']),
  'P015':dict(paragraphs=[38],primary=38,reported_version=None,
   usage='Used Slingshot in R to infer pseudotime for chick clusters spanning presomitic mesoderm and neural identities, after separately described Scanpy/harmonypy processing.',
   caution='Neither an edition nor the exact Slingshot embedding, root/end constraints or complete command is established. The10-neighbour/40-PC settings in the same paragraph belong to prior Scanpy graph construction; they are not assigned to Slingshot. Biological stage filtering and cluster merging are explicit upstream study choices, not automatic adapter input repairs.',
   operations=['developmental pseudotime','selected-study-cluster trajectory']),
  'P073':dict(paragraphs=[44],primary=44,reported_version='2.10.0',
   usage='Used Slingshot2.10.0 for a naive-to-memory B-cell trajectory, then divided pseudotime into six quantiles for separate dynamic-splicing and sQTL analyses.',
   caution='The named paragraph does not establish the exact fitting command, embedding or quantile tie/boundary rules. ANOVA and lme4 genotype-by-pseudotime interactions, including quadratic terms and individual random effects, are separate downstream models. Do not attribute them to Slingshot or silently invent a six-bin implementation.',
   operations=['naive-to-memory B-cell pseudotime','input to separate six-quantile downstream analysis']),
  'P165':dict(paragraphs=[16,17],primary=16,reported_version=None,
   usage='Applied Slingshot to major epithelial-rich spatial neighbourhood states, reporting an origin at cluster3, a branch at cluster2 and paths toward repair cluster4 and immune-refractory cluster0; interpreted this topology alongside separate SpaceFlow ordering and tumour-burden correlations.',
   caution='This positive Results use was missed by the original Methods-oriented extractor. Figure3h displays topology on UMAP, but the named contexts do not establish the fitting representation, package edition or complete command. SpaceFlow pseudo-spatiotemporal inference and balance/correlation tests remain separate. Keep neighbourhood observations distinct from an inferred single-cell input.',
   operations=['spatial-neighbourhood lineage topology','reported cluster3-to2 bifurcation','separate SpaceFlow and correlation interpretation'])
 },
 'azimuth':{
  'P123':dict(paragraphs=[16,47],primary=47,reported_version=None,
   usage='Used Azimuth-based PBMC annotations together with marker genes and previous studies to support manual major and fine cell-type annotation.',
   caution='The named contexts do not establish an Azimuth edition, exact reference release or executed mapping command. Scanpy1.9.8, its normalization and Harmony-adjusted PCs describe separate processing; their settings are not borrowed as Azimuth arguments. No Azimuth runtime is admitted by this review.',
   operations=['reference-informed manual PBMC annotation']),
  'P187':dict(paragraphs=[11],primary=11,reported_version=None,
   usage='Used Azimuth in R with the supplied liver reference to transfer more granular annotations to gene-expression data after separate decontamination, Harmony integration and clustering.',
   caution='No Azimuth package version, liver reference release or complete mapping command is established. Prior Seurat IntegrateLayers/Harmony processing is separate. This source review does not qualify an Azimuth runtime or reproduce the liver analysis.',
   operations=['liver-reference annotation transfer']),
  'P213':dict(paragraphs=[8,33,41],primary=8,reported_version=None,
   usage='Classified OneK1K cells with the human PBMC Azimuth reference at L1/L2 resolution and separately used its L2 marker panel in sex-biased-gene comparisons.',
   caution='The reported Seurat4.4.0 version describes normalization/batch processing, not an established Azimuth version. Reference release and complete mapping command remain unspecified. Dendritic-label merging, rare-type exclusions from selected analyses, proportions and marker-overlap tests are separate downstream choices; no cells or labels are automatically altered by this review.',
   operations=['human-PBMC L1/L2 cell annotation','reference L2 marker-panel use'])
 }
}
BACKGROUND={'azimuth':{'P083':[2]},'slingshot':{}}
NOT_SOFTWARE={'azimuth':{'P018':[108]},'slingshot':{}}
PROPOSED_AZIMUTH_PATTERN=r'(?-i:(?<![A-Za-z0-9_])Azimuth(?![A-Za-z0-9_]))'
