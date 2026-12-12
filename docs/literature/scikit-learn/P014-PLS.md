# P014 partial least squares analysis of fossil, soil and modern samples

Bromage and colleagues used scikit-learn PLSRegression to plot class differences among metabolite profiles from early human sites and modern controls. Figure 2 shows 24 profiles from five categories. Supplementary Table 14 provides the abundance measurements, the selected feature names and the 20 leading variable importance in projection (VIP) scores. [Paper and Fig. 2](https://www.nature.com/articles/s41586-025-09843-w) · [Supplementary Table 14](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851940.1/41586_2025_9843_MOESM16_ESM.xlsx)

## What can be reproduced

The refit used the 100 metabolites listed in Table 14b. We paired the `Group Name` and `PMID Name` fields in Table 14a, used `Area (Max.)` for intensity and assigned zero to unrecorded sample–metabolite pairs. Among the 2,400 fitted cells, 355 have a positive reported area. There are no duplicated sample–metabolite pairs for these selected features. This matrix recovers all 100 published ANOVA F statistics, all 100 Kruskal–Wallis H statistics and their 200 corresponding p-values within relative tolerance 1e−7 (absolute floor 1e−12 for the H test and both test statistics). [Reconstruction measurements](P014-PLS-RECONSTRUCTION.json)

| Category in Table 14a | Samples | Numeric response in this reconstruction |
| --- | ---: | ---: |
| Diet | 1 | 0 |
| Fossil | 8 | 1 |
| Modern | 7 | 2 |
| Soil | 2 | 3 |
| Soil Carbonate | 6 | 4 |

We fitted a single numerical response using two components with scikit-learn's default training-set scaling. The alphabetical numeric encoding recovers the complete set of 20 highest-ranked VIP features and every published VIP value within 5.03 × 10⁻⁹ in both scikit-learn 1.3.2 and 1.7.1. The importance calculation weights squared normalized X weights by the Y variation represented by each component. The methods report Python 3.10.12 and leave the scikit-learn release and category codes unspecified. A change in the numeric category ordering can change the fitted projection. [Methods and Table 14d](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/) · [Original-release comparisons](P014-PLS-RECONSTRUCTION.json)

All 24 computed sample scores landed within one quarter of the corresponding plotted marker's smaller half-width. We calibrated page 4 of the article PDF from the six labelled ticks on each axis, grouped markers by their legend colour, then matched computed scores to plotted centres within each category by minimum total page distance. The largest centre error was 0.235 PDF points. The largest differences in score units were 0.00525 on PLS1 and 0.0117 on PLS2. This compares the observed class-specific point clouds. The paper provides specimen labels on the image and no underlying sample-coordinate table. These fitted scores do not establish classification accuracy on new samples. [Figure 2 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851940.1/PMC12851940.1.pdf)

A separate StandardScaler and full-SVD PCA fit on the same 24 × 100 measurements recovers all 200 PC1 and PC2 loadings in Supplementary Table 14b. Both original releases orient the two axes as printed. The largest absolute difference was 3.25 × 10⁻¹¹. [PCA comparisons](P014-PLS-RECONSTRUCTION.json)

**Feature-selection warning.** The methods describe selecting the 100 metabolites with the largest variance across samples. Ranking all 5,818 named metabolites by variance of the zero-filled raw area matrix recovers only six of the 100 published names. The underlying variable-selection procedure remains unresolved. For the published model, supply the features from Table 14b. The cited MassIVE metabolomics inventory lists 88 raw files, 88 mzML files and one parameter XML file. [Paper methods](https://www.nature.com/articles/s41586-025-09843-w) · [MassIVE inventory](https://massive.ucsd.edu/ProteoSAFe/dataset_files.jsp?task=e76ea3e3e2c945c8969d5cbd38c95aaf)

## Packaged results

With both 1.3.2 and 1.7.1 settings, native Java PLS agreed with the corresponding original estimator within 4.45 × 10⁻¹⁵ across 48 sample-score values and 1.56 × 10⁻¹⁵ across 100 VIP values. The upstream adapter matched every one of these values exactly for both releases. The Java fits also recovered all 24 Figure 2 markers, the top 20 VIPs, and all 200 published PC loadings at the tolerances above. [Packaged comparisons](P014-PLS-PACKAGED.json) · [Result archive verification](P014-PLS-ARCHIVE.json)

## Repeat the comparison

Download the unmodified workbook and PDF from the links above. The [reference receipt](P014-PLS-REFERENCES.json) gives file sizes and SHA-256 hashes. The extraction and figure verifier use NumPy, SciPy, openpyxl and PyMuPDF. Validation used openpyxl 3.1.5 and PyMuPDF 1.26.5. Each output path below should be new. Run the following from the repository root.

```shell
python tools/literature/scikit-learn/p014_pls_study.py prepare \
  --workbook 41586_2025_9843_MOESM16_ESM.xlsx --out study-input

java -jar omicsmatic.jar sklearn pls --matrix study-input/predictors.tsv \
  --response study-input/response.tsv --components 2 --scale true \
  --reference-version 1.7.1 --out java-fit --no-log --no-config

java -jar omicsmatic.jar sklearn pca --matrix study-input/standardized-predictors.tsv \
  --components 2 --reference-version 1.7.1 --out java-pca --no-log --no-config

python tools/literature/scikit-learn/p014_pls_study.py compare \
  --inputs study-input --run java-fit --pca-loadings java-pca/loadings.tsv \
  --pdf PMC12851940.1.pdf --out figure-check
```

For an independent direct scikit-learn fit, run `p014_pls_study.py original --inputs study-input --out original-fit` under the selected scikit-learn release. Use `--run original-fit --pca-loadings original-fit/pca-loadings.tsv` with the same `compare` command. The comparator writes an aggregate JSON report and per-feature and per-sample audit tables. Public study-source checksums and verification measurements are retained in Git. Private recovery records retain the generation-pinned source and fitted-result locations.
