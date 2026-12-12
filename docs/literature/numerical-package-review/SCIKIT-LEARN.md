# Scikit-learn in the 250-paper corpus

The frozen XML screen identified 46 source paragraphs in 26 papers. Twenty papers describe a direct analysis, three use scikit-learn exclusively for an executed comparator, and three list it as a dependency without naming an operation. Ten papers report a package version. Two availability paragraphs are repeated in P118 and P157, yielding 44 distinct source-text hashes. Every match names the package.

The evidence record includes every section, paragraph index and text SHA-256, together with each XML checksum and DOI. [Machine-readable adjudication](SCIKIT-LEARN.json) · [Canonical source matches](SOURCE-MATCHES.json)

Java t-SNE embedded all 15,453 distinct HFFc6 regions and shared 99.26–99.95% of the 30 nearest mapped neighbors with three matching scikit-learn refits. The original-runtime adapter reproduced all 92,718 reference coordinates. Figure 4f gene counts differed under the reconstructed thresholds. The separate P003 Yeo–Johnson transformation before SPIN state modeling still needs validation. [P003 comparison](../scikit-learn/TSNE.md)

Java reproduced all 24 plotted P014 metabolite sample positions and all 20 published VIP scores. In P024, 2,612 held-out predictions on released donor-level expression agreed with scikit-learn 1.3.0 within 6.24 × 10⁻¹³. [PLS results](../scikit-learn/PLS.md)

| Paper | Role | Reported scikit-learn | Computational use | Source paragraphs |
|---|---|---|---|---|
| P003 | Analysis | Unreported | Transformed TSA-seq and DamID scores with Yeo–Johnson before joint compartment modeling, and embedded chromatin structure features with t-SNE. | [106, 128](https://doi.org/10.1038/s41586-025-09890-3) |
| P005 | Analysis | Unreported | Factorized cell2location abundance estimates to identify spatially co-occurring cell types. | [60](https://doi.org/10.1038/s41586-025-09887-y) |
| P007 | Analysis | Unreported | Applied isotonic regression to make an imputed event–age trajectory monotone before interpolation. | [114](https://doi.org/10.1038/s41586-026-11053-x) |
| P009 | Analysis | 1.0.2 | Standardized and clustered spatial gene-expression trajectories, then fitted cell-type-specific LassoCV age predictors. | [73, 76, 118](https://doi.org/10.1038/s41586-024-08334-8) |
| P014 | Analysis | Unreported | Scaled metabolite measurements before PCA and used PLSRegression with numerical group labels for partial least squares discriminant analysis. | [76, 78, 81](https://doi.org/10.1038/s41586-025-09843-w) |
| P017 | Analysis | Unreported | Computed a t-SNE embedding of log-transformed gene-family abundance profiles across samples. | [56](https://doi.org/10.1038/s41586-023-06955-z) |
| P024 | Comparator | Unreported | Evaluated partial least squares regression against a neural network for predicting neuropathology stage and dementia status from immune-cell data. | [106](https://doi.org/10.1038/s41586-025-09573-z) |
| P037 | Analysis | 0.22.1 | Used DBSCAN clustering and kernel-density estimation in computational protein-domain annotation. | [66](https://doi.org/10.1038/s41586-023-06838-3) |
| P043 | Analysis | Unreported | Used silhouette scores to choose a graph-clustering resolution and nonnegative matrix factorization to derive cis-regulatory modules. | [37, 47](https://doi.org/10.1038/s41586-023-06824-9) |
| P060 | Analysis | Unreported | Found each cell’s nearest spatial neighbors to construct local cell-type composition profiles. | [76](https://doi.org/10.1038/s41586-023-06808-9) |
| P061 | Analysis | Unreported | Applied incremental PCA to chromatin contact data, robust scaling to methylation values, and univariate feature selection with random forest regression to predict transcript or exon measurements. | [61, 85, 96, 102](https://doi.org/10.1038/s41586-023-06805-y) |
| P062 | Analysis | 1.6.1 | Used linear regression in the neuronal study’s statistical analysis. | [41, 77](https://doi.org/10.1038/s41586-026-10964-z) |
| P070 | Analysis | Unreported | Used the cell2location wrapper around scikit-learn NMF to identify spatial microenvironments of colocalizing cell clusters. | [38](https://doi.org/10.1038/s41586-023-06806-x) |
| P083 | Library list | 1.5.2 | Listed scikit-learn for ArchMap query-to-reference mapping and downstream analyses. The paper gives no specific scikit-learn estimator. | [48](https://doi.org/10.1038/s41588-026-02756-y) |
| P093 | Analysis | 0.24.2 | Used nearest-neighbor, random forest and calibrated linear SVM classifiers to annotate cells. Calculated classification metrics and configured a one-versus-rest comparator. | [31, 37, 41, 45, 46, 55, 57, 59](https://doi.org/10.1038/s41588-024-01993-3) |
| P095 | Comparator | Unreported | Used ElasticNetCV to train a PrediXcan-style expression predictor for each gene as a comparator for sequence-based models. | [18](https://doi.org/10.1038/s41588-023-01574-w) |
| P118 | Comparator | Unreported | Used the linked KNNImputer as a phenotype-imputation comparator to AutoComplete. | [59, 64](https://doi.org/10.1038/s41588-023-01558-w) |
| P148 | Analysis | 1.2.2 | Trained and cross-validated a random forest classifier to estimate colorectal cancer likelihood from existing metagenomic profiles. | [44](https://doi.org/10.1038/s41588-026-02692-x) |
| P157 | Library list | 0.24.1 | Listed scikit-learn among software used for human blood eQTL and pQTL analysis. The package list gives no individual estimator or operation. | [71, 79](https://doi.org/10.1038/s41588-024-01896-3) |
| P173 | Analysis | Unreported | Calculated principal components of significantly associated CpGs to estimate independent signals for each metabolic trait. | [10](https://doi.org/10.1016/j.ajhg.2024.11.012) |
| P181 | Analysis | Unreported | Fitted a separate PCA to standardized binned RNA coverage for each gene to obtain transcriptomic phenotypes. | [9](https://doi.org/10.1016/j.ajhg.2026.06.005) |
| P184 | Analysis | 1.7.1, 1.0.1 | Used PCA and a random forest ancestry classifier for benchmarking, then used PCA separately to examine population structure in learned representations. | [28, 31](https://doi.org/10.1016/j.ajhg.2026.06.003) |
| P190 | Analysis | Unreported | Used Gaussian process regression to estimate covariate-dependent weights for splicing-QTL discovery. | [19](https://doi.org/10.1016/j.ajhg.2025.10.012) |
| P234 | Analysis | 1.3.2 | Used PCA within each gene cluster to summarize shared axes of normalized, residualized expression. | [12](https://doi.org/10.1016/j.ajhg.2026.02.022) |
| P240 | Analysis | Unreported | Fitted random forest models of biobank enrollment and used recursive feature elimination to select predictors. | [9](https://doi.org/10.1016/j.ajhg.2026.02.011) |
| P250 | Library list | 1.3.0 | Listed scikit-learn as a MILTON pipeline dependency. The requirements paragraph gives no estimator or specific analysis step. | [51](https://doi.org/10.1038/s41588-024-01898-1) |

### Source ambiguities

P009 reports scikit-learn 1.0.2 in a general package list and specifies `n_init='auto'` for KMeans. The upstream API dates that option to 1.2, so the exact runtime for the reported KMeans call remains unresolved. [KMeans API](https://scikit-learn.org/stable/modules/generated/sklearn.cluster.KMeans.html)

P037 correctly identifies DBSCAN and KernelDensity. It also attributes `argrelextrema` to scikit-learn. The documented function belongs to `scipy.signal`. [SciPy API](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.argrelextrema.html)

P093 gives a singular `metric` namespace for the confusion-matrix step. The documented function is `sklearn.metrics.confusion_matrix`. [Scikit-learn API](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.confusion_matrix.html)

P184 reports release 1.7.1 for the PCA and random forest benchmark and 1.0.1 for the separate PCA of learned ancestry representations. [Study methods](https://doi.org/10.1016/j.ajhg.2026.06.003)
