"""Primary Milo roles; original author commands and whole papers stay separate."""
ROLES={
 'P008':dict(paragraphs=[76,83],primary=76,reported_version=None,
  usage='Constructed Milo neighbourhoods on per-species Harmony embeddings for a human-mouse genital-tubercle comparison; separately used neighbourhood differential abundance and neighbourhood-associated expression analysis for organoid perturbations.',
  caution='The named primary text does not report a Milo edition. The linked MIT caller uses k15/d25/prop0.05 for one neighbourhood graph and imports a precomputed Spearman/FDR0.05/five-scramble matching table. That table is not a Euclidean mutual-nearest-neighbour computation. The publication reports absolute logFC>0.5 and adjusted P<0.05; an inspected organoid caller instead assigns marker groups using SpatialFDR<0.05 and positive logFC>1. Preserve both recipes and the unestablished publication execution revision. Original Milo graph/DA/marker controls do not reproduce the separate cross-species matching.',
  operations=['per-species Harmony neighbourhood graphs','separate precomputed cross-species matching input','perturbation neighbourhood abundance','neighbourhood-associated expression']),
 'P085':dict(paragraphs=[34,50],primary=34,reported_version='1.8.1',
  usage='Used Milo1.8.1 negative-binomial neighbourhood models on scANVI representations in four snRNA-seq datasets and tested abundances stratified by consensus CellTrek regional annotations.',
  caution='scANVI representation fitting and repeated CellTrek mapping with regional consensus are separate prerequisites. The inspected linked Rmd uses k30/d30 but lacks declared source terms; it was inspected without executing or redistributing that author code. The project uses unchanged licensed Milo source and declared controls, not an inferred complete author environment.',
  operations=['scANVI neighbourhood differential abundance','four separate snRNA datasets','CellTrek regional stratification']),
 'P087':dict(paragraphs=[9,10,12,57],primary=57,reported_version='1.8.1',
  usage='Used MiloR1.8.1 to test lineage and cell-state neighbourhood abundance by disease, sex and aetiology; the myeloid analysis explicitly restricted patients to those with more than50 myeloid cells.',
  caution='This is a recovered positive primary use. The frozen case-sensitive extractor recognised miloR and Milo but missed the reported MiloR spelling. Preserve all original observations and account for this new observation explicitly during later admission. The patient restriction is a study selection, not an automatic input repair. ggpubr t tests and Seurat differential expression remain separate.',
  operations=['lineage differential neighbourhood abundance','disease/sex/aetiology comparisons','explicit study patient selection']),
 'P100':dict(paragraphs=[10,46],primary=46,reported_version='2.0.0',
  usage='Used MiloR2.0.0 buildGraph with k30/d30 on X_pca_harmony, refined neighbourhood centre sampling and testNhoods with a library/centrifugation covariate; interpreted spatial FDR<0.05.',
  caution='The paper reports makeneighborhoods and10% sampling for T/NK and Mono/DC versus30% for B cells. The inspected notebook calls original makeNhoods(prop0.3,k30,d30,refinedTRUE): prop selects candidate centres, not an external truncation of input cells. It fits ~Centrifugation+disease_status. Mixed active Mono/DC inputs and B-cell output filenames do not establish execution for every lineage. The linked author code lacks declared source terms and was only inspected. The project does not silently correct the published spelling or infer all author settings.',
  operations=['Harmony k30/d30 neighbourhood graph','refined centre sampling','library-adjusted differential abundance','spatial-FDR decisions'])
}
