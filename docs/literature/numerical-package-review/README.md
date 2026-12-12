# Numerical and imaging packages in the source papers

Across 39 of the 250 frozen papers, the authors named six additional packages in 59 distinct paper–package observations. Forty-eight describe analytical work, three describe a method executed as a comparator, and eight identify software used without assigning a specific function. All 105 matching source paragraphs were reviewed. [Source paragraphs](SOURCE-MATCHES.json) · [Five-package review](FIVE-PACKAGES.json) · [Scikit-learn source review](SCIKIT-LEARN.md)

| Package | Papers | Analysis | Comparator only | Library list only |
|---|---:|---:|---:|---:|
| scikit-learn | 26 | 20 | 3 | 3 |
| SciPy | 15 | 13 | 0 | 2 |
| NumPy | 10 | 8 | 0 | 2 |
| statsmodels | 6 | 5 | 0 | 1 |
| semopy | 1 | 1 | 0 | 0 |
| DiAna | 1 | 1 | 0 | 0 |

**Current software coverage.** Native full-SVD PCA reproduced every deposited whole-blood gene cluster in P234. SciPy correlations and seven original group tests have been qualified, with paper-specific comparisons in P009, P014 and P234. NumPy line fits have native and original paths and paper comparisons in P007 and P009. Other operations in these papers, including P009 coordinate permutation, require separate validation. P204 now has a native and original-release comparison of allele frequencies and signed LD. Its 390,865-participant UK Biobank refit requires controlled genotypes. [P204 comparison](../numpy/P204.md) P003 now has a native and original scikit-learn t-SNE comparison. The separate P003 Yeo–Johnson transformation before SPIN state modeling still needs validation. [P003 comparison](../scikit-learn/TSNE.md) P014 and P024 now have paper-specific PLSRegression comparisons. [PLS results](../scikit-learn/PLS.md) Seven further NumPy attributions, 12 SciPy attributions and 22 scikit-learn attributions still lack paper-specific checks. Statsmodels regression and published contrast inference have been qualified. Semopy and DiAna remain pending. [Regression methods and study comparisons](../statsmodels/README.md) [Native PCA](../scikit-learn/PCA.md) · [SciPy methods](../scipy/README.md) · [NumPy methods and study comparisons](../numpy/README.md)

NumPy already appeared in the released analysis code for P011. Its ten article-text observations span other papers, so this admission contributes six article labels and five additional names across the combined catalog. The fourteen previously documented released-code observations retain their original provenance. [P011 released-code sources](../destruct/COMPANION-TOOLS.md)

## Scientific roles

The scikit-learn review includes all 26 papers and distinguishes the estimator, benchmark or dependency list for each. [Scikit-learn paper table](SCIKIT-LEARN.md)

| Package | Paper | Role reported by the authors | Package version | Source paragraphs |
|---|---|---|---|---|
| SciPy | P009 | Used Pearson and Spearman correlations, the two-sided Mann–Whitney U test, a median-centered Levene test and B-spline smoothing in analyses of spatial aging. | 1.8.0 | [68, 73, 111, 118](https://doi.org/10.1038/s41586-024-08334-8) |
| SciPy | P014 | Performed ANOVA and Kruskal–Wallis group comparisons. | Unreported | [76](https://doi.org/10.1038/s41586-025-09843-w) |
| SciPy | P016 | Applied hierarchical linkage to Euclidean distances among simulated spatial coordinates to identify clusters. | Unreported | [36](https://doi.org/10.1038/s41586-023-06845-4) |
| SciPy | P024 | Filled holes in spatial domain masks and applied the paired Wilcoxon test to subtype densities. The article calls it a paired rank-sum test and identifies the scipy wilcoxon routine. | Unreported | [56, 57](https://doi.org/10.1038/s41586-025-09573-z) |
| SciPy | P062 | The paper jointly attributes its excitability linear mixed-model analysis and Benjamini–Hochberg adjustment to statsmodels and SciPy. It does not assign each step to a particular library. | 1.15.2 | [41, 77](https://doi.org/10.1038/s41586-026-10964-z) |
| SciPy | P065 | Calculated statistics in SciPy. The software attribution does not identify the individual SciPy functions. | 1.6.0 | [31](https://doi.org/10.1038/s41586-023-06936-2) |
| SciPy | P075 | Used SciPy and GraphPad Prism for statistical comparisons, including normality, paired and independent group tests. The paper does not assign individual tests to one of the two packages. | Unreported | [64](https://doi.org/10.1038/s41588-026-02776-8) |
| SciPy | P079 | The authors attribute the statistical tests in the Results to SciPy in Python 3.10.13. The individual tests are reported in the corresponding sections and figure legends. | 1.11.4 | [53](https://doi.org/10.1038/s41588-024-01989-z) |
| SciPy | P098 | Applied k-means to chromatin states across Group 4 EnhBiv-enriched promoters. | 1.13.0 | [38](https://doi.org/10.1038/s41588-026-02745-1) |
| SciPy | P121 | The authors attribute six-group k-means clustering to SciPy. Their reported argument names leave the exact callable uncertain. | Unreported | [41](https://doi.org/10.1038/s41588-023-01565-x) |
| SciPy | P157 | The code-availability inventory lists the SciPy version without assigning a particular calculation to it. | 1.6.2 | [71, 79](https://doi.org/10.1038/s41588-024-01896-3) |
| SciPy | P161 | Used a two-sided independent-samples t-test to compare groups. | Unreported | [72](https://doi.org/10.1038/s41588-026-02665-0) |
| SciPy | P193 | Numerically integrated differential equations for RNA-splicing kinetics using scipy.integrate. | Unreported | [12](https://doi.org/10.1016/j.ajhg.2025.10.002) |
| SciPy | P234 | Calculated within-chromosome Spearman correlations for pairs of genes using normalized, residualized expression. | 1.10 | [7](https://doi.org/10.1016/j.ajhg.2026.02.022) |
| SciPy | P250 | SciPy appears in the MILTON software and analysis/visualization dependency lists. An individual SciPy operation is unspecified. | 1.11.4 | [51, 52](https://doi.org/10.1038/s41588-024-01898-1) |
| NumPy | P003 | Found the leading eigenvector of the standardized chromosome contact correlation matrix to identify A/B compartments. | Unreported | [138](https://doi.org/10.1038/s41586-025-09890-3) |
| NumPy | P007 | Fit a degree-one least-squares polynomial to align ages inferred for humans and each nonhuman great ape species. | Unreported | [115](https://doi.org/10.1038/s41586-026-11053-x) |
| NumPy | P009 | Fit a line to median predicted age and permuted cell coordinates within each spatial subregion for a null comparison. | 1.21.6 | [79, 97, 118](https://doi.org/10.1038/s41586-024-08334-8) |
| NumPy | P038 | Used custom Python programs built with OpenCV and NumPy to quantify vesicle colocalization, connectivity and transfer in microscopy images. The paper attributes the programs jointly to the two libraries. | Unreported | [107, 110, 113](https://doi.org/10.1038/s41586-026-10993-8) |
| NumPy | P062 | Took square roots of Scanpy total-normalized counts for expression plots and differential expression analysis. | 2.0.2 | [41, 43](https://doi.org/10.1038/s41586-026-10964-z) |
| NumPy | P065 | Used numerical random sampling and array maximum-index calculations in the authors’ computational analysis. | 1.19.5 | [31, 33, 51, 52](https://doi.org/10.1038/s41586-023-06936-2) |
| NumPy | P121 | Processed ChIP-seq tables and other numerical data with pandas and NumPy. The individual operations assigned to each library are unspecified. | 1.12.5 | [41](https://doi.org/10.1038/s41588-023-01565-x) |
| NumPy | P157 | The code-availability inventory gives the NumPy version. It does not identify a specific NumPy calculation. | 1.20.1 | [71, 79](https://doi.org/10.1038/s41588-024-01896-3) |
| NumPy | P204 | Computed cohort minor allele frequencies and within-gene linkage disequilibrium matrices for summary-statistic analyses. | 1.23.5 | [36](https://doi.org/10.1016/j.ajhg.2025.09.012) |
| NumPy | P250 | The MILTON software lists NumPy in its development and analysis/visualization environments. The article does not isolate an individual NumPy operation. | 1.22.4 | [51, 52](https://doi.org/10.1038/s41588-024-01898-1) |
| statsmodels | P009 | Listed statsmodels among the analysis and plotting packages. The text assigns the named correlation and rank tests to SciPy. | 0.13.2 | [118](https://doi.org/10.1038/s41586-024-08334-8) |
| statsmodels | P062 | Fit generalized estimating equations for excitatory-cluster cell counts. The paper also names statsmodels with SciPy for mixed-model and false-discovery-rate analysis, and with semopy for directed mediation. | 0.14.5 | [41, 77](https://doi.org/10.1038/s41586-026-10964-z) |
| statsmodels | P084 | Fit covariate-adjusted binomial generalized linear models for binary clinical outcomes and ordinary least squares models for continuous outcomes in blood-trait association tests. | 0.13.2 | [52](https://doi.org/10.1038/s41588-023-01600-x) |
| statsmodels | P194 | Fit linear regressions testing the association between predicted loss-of-function burden and polygenic risk scores in sex-stratified analyses. | 0.14.6 | [37](https://doi.org/10.1016/j.ajhg.2026.05.013) |
| statsmodels | P240 | Fit univariate binomial generalized linear models to quantify associations between individual clinical features and enrollment in ATLAS. | Unreported | [8](https://doi.org/10.1016/j.ajhg.2026.02.011) |
| statsmodels | P246 | Estimated directions of effect for CASR phenome-wide associations using logistic models adjusted for age, sex and ten genetic principal components. | 0.14.1 | [10](https://doi.org/10.1016/j.ajhg.2025.06.013) |
| semopy | P062 | The authors used semopy together with statsmodels for directed mediation in their observational human analysis. The contribution of each package is unspecified. | 2.3.11 | [41, 77](https://doi.org/10.1038/s41586-026-10964-z) |
| DiAna | P062 | Measured colocalized areas in multichannel microscopy images using the ImageJ DiAna plugin across several marker comparisons. | Unreported | [53, 54, 55, 56, 58, 59, 60, 76](https://doi.org/10.1038/s41586-026-10964-z) |

## Source verification

The screen checked each uncompressed article XML against its frozen SHA-256. It examined the same section and list-item paragraphs as the main collector. Each admitted role carries its DOI, evidence index, section and a SHA-256 of normalized original paragraph text. Multiple paragraph matches in a single article contribute just one observation for each package. [Screening code](../../../tools/literature/numerical-package-review/scan.py) · [Catalog generator](../../../tools/literature/numerical_catalog.py)
