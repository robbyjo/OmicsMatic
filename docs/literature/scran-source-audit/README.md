# scran primary-source roles

This review checks all 250 frozen primary XMLs and records six scran paragraphs
in three papers. The duplicated P082 code-availability text contributes one
software use. Bibliographic superscripts are omitted for name matching while
the original text hashes and selected evidence anchors remain exact.

[P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) uses scran 1.34.0 for patient-blocked variance modelling, variable-gene
selection, Jaccard shared-neighbour graphs from PCA, and upregulated markers.
[P082](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631769/) uses marker testing; its primary code availability names 1.28.2, while the
selected Methods near-name version remains null. [P087](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649586/) uses 1.30.2 for graph-based
cluster similarities. Normalization in P051 belongs to scuttle; Louvain,
modularity, AUC scoring and manual annotation merges retain their own package
and investigator roles.

**Pending:** no scran runtime has been installed or qualified by this audit.
P082's exact design matrix, test-direction/selection behavior and literal
effect-threshold notation still require author-code and runtime review.
Full historical author recipes remain unverified. The catalog and all
existing reviews remain unchanged; this report grants no implementation credit.

The separate [original-source review](RELEASE-SOURCE-REVIEW.json) checks the
exact official 1.28.2, 1.30.2 and 1.34.0 source archives without extracting or
installing them. All declare GPL-3. The design argument is supported, but it
selects a fitted linear model using gene-wise residual variance instead of
the default Welch path. The source adds group terms itself; a duplicated or
confounded author design cannot be silently repaired. A named reduced-dimension
graph call uses that reduction directly and delegates graph construction to
bluster. These are static source findings; original runtime and author-notebook
execution remain pending.

The [read-only P082 author-code review](P082-AUTHOR-SOURCE-REVIEW.json) pins all
eight figure-source notebooks. Their blobs are identical in the two inspected
trees, including the initial code commit. Figure6/7 load precomputed supplementary
marker tables for pathway analysis and apply strict FDR<0.05 and
summary.logFC>0.25 filters. They do not contain the upstream scran call or model
matrix. These downstream filters do not replace the Methods criteria or resolve
the complete author recipe. The notebooks were neither executed nor copied
into this project; no study data were downloaded.

```text
python -B tools/literature/scran_source_audit.py --xml-cache D:/projects/JLinAlg/build/literature-review/xml --check docs/literature/scran-source-audit/SOURCE-REVIEW.json
python -B tools/literature/scran_release_source_audit.py --allow-download --check docs/literature/scran-source-audit/RELEASE-SOURCE-REVIEW.json
python -B tools/literature/scran_author_source_audit.py --allow-download --check docs/literature/scran-source-audit/P082-AUTHOR-SOURCE-REVIEW.json
```
