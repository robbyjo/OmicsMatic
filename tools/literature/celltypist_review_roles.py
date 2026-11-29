"""Original reported roles; standalone controls do not reproduce entire popV."""
ROLES={
 'P008':dict(paragraphs=[82],reported_version=None,
  usage='Trained a custom uterovaginal epithelial CellTypist model using the top 200 genes per cell type ranked by absolute regression coefficients, transferred labels to untreated organoids, and plotted predicted probabilities.',
  caution='No CellTypist edition, full fitting recipe or model artifact is established by this named paragraph. The project two-pass top-200 control preserves the entire supplied input and is a declared source comparison, not an inferred author execution.',
  operations=['custom model training','top-200 features per cell type','untreated-organoid label transfer','probability dotplot']),
 'P093':dict(paragraphs=[5,31,47],reported_version='1.6.0',
  usage='Used Celltypist 1.6.0 as an expert in popV 0.2.2; trained with check_expression=False and max_iter=500, enabled majority voting in ordinary mode and disabled it in fast mode.',
  caution='The paper describes majority-vote purity as confidence. The inspected unmodified popV0.2.2 caller instead stores the maximum original sigmoid probability, and supplies a reference subsample with n_jobs=10. Keep the paper statement, caller behavior, original reference selection and separate native vote-purity statistic distinct. The standalone project control explicitly uses n_jobs=1 and does not execute or qualify all popV experts.',
  operations=['popV component training','majority-voting annotation','fast raw annotation','paper-versus-caller confidence discrepancy']),
 'P094':dict(paragraphs=[30],reported_version='1.6.3',
  usage='Used CellTypist 1.6.3 to transfer labels from scRNA-seq cells to Stereo-seq spatial transcriptomics.',
  caution='The named paragraph does not establish a complete CellTypist command, exact model or hyperparameters. Stereopy0.12.1, SAW, Tangram and COMMOT perform separate processing or downstream work; their editions and operations are not assigned to CellTypist.',
  operations=['scRNA-seq to Stereo-seq label transfer'])
}
BACKGROUND={'P083':[2]}
