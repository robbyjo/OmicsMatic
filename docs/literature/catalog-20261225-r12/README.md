# Omics and GWAS catalog, 25 December 2026, revision 12

Search **4,402 reported uses** across **250 papers**, **3,977 distinct paper–tool pairs** and **1,062 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --id vgam --release 1.1-6 --out classes
java -jar omicsmatic.jar omics-catalog search --paper P137 --id betareg --out burden
java -jar omicsmatic.jar omics-catalog search --paper P137 --id review-r-stats --out linear
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r11 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Follow each action in the output. If an eligible licensed installation, input or dependency is unavailable, skip the affected analysis. Catalog search exports the [evidence](tool-uses.tsv) and [implementation status](implementation-status.tsv) without running the analyses.

## Two regression analyses

The [new observations](tool-uses.tsv#L4402-L4403) distinguish a four-category outcome from a continuous proportion. See the [Java regression guide](../study-regression.md) before choosing a model or reference level. The catalog identifies reported methods. The Java commands support selected calculations and do not reproduce the original studies.

### P128 · VGAM

[Methods, paragraph 56](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553296/#Sec34) describes a multinomial logistic model for four amyloid and tau classes. The authors included a continuous Alzheimer’s disease polygenic risk score (PRS), age at measurement, sex, education, APOE ε4 and ε2 dosages, ancestry group and ten principal components. They averaged participant-level predicted probabilities at each PRS value. Use `study-regression vgam` for this type of fit and averaging. The ordinal staging analysis uses a separate model.

Both Methods and the [reporting form, page 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553296.1/41588_2026_2722_MOESM2_ESM.pdf#page=1) identify VGAM 1.1-6. The [release citation](version-evidence.tsv#L165) corroborates observation 4,401.

### P137 · betareg

[Methods, paragraph 84](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/#Sec31) assigns beta regression to proportional burden and linear regression to immune dN/dS. The [reporting form, page 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695633.1/41588_2025_2349_MOESM2_ESM.pdf#page=1) names R 4.4.2. The betareg release remains unspecified.

For `study-regression betareg`, match the covariates to the dataset. The authors' [FF-WGS model](https://github.com/elakatos/EPICC_immune_analysis/blob/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/5.fig.intra-tumour_differences.R#L12-L22) included sample type, tissue type, patient, immune escape and purity. Their [FFPE-PS model](https://github.com/elakatos/EPICC_immune_analysis/blob/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/5.fig.intra-tumour_differences.R#L57-L67) included sample type, patient and purity. Both treated purity as continuous and the other variables as categorical. The authors selected the smallest and largest estimated patient coefficients from the mean model. These are contrasts against a reference patient. The [repeated FF-WGS call](https://github.com/elakatos/EPICC_immune_analysis/blob/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/5.fig.intra-tumour_differences.R#L454) adds no new model. Observation 4,402 covers the reported analysis and both formulas.

## Verify the edition

The [review](review.json) pins the preceding edition, two article XML files, two reporting forms and one public R script. Save all five sources to a single directory under the recorded filenames and run this command from the project root.

```sh
python -B tools/literature/roll_catalog.py --edition 20261225-r12 --sources SOURCES
```

The audit checks all five hashes, the one-based body paragraphs and the R calls for each formula and patient contrast. It reads the R file without executing it. Inspect the software fields on page 1 of each form visually. Omitting `--sources` verifies only the catalog tables. The [previous edition](../catalog-20261225-r11/README.md) remains available.
