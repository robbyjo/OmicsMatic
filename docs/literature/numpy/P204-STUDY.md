# P204 · Rare-variant frequencies and linkage disequilibrium

McCaw and colleagues used NumPy 1.23.5 to calculate minor allele frequencies (MAFs) and within-gene linkage disequilibrium (LD) for COAST-SS. The UK Biobank analysis retained autosomal biallelic variants and required at least three distinct rare variants per gene after collapsing ultra-rare variants within each gene and annotation class. The article describes a 145,735-person cohort and a larger 390,865-person cohort. The original participant dosages, variant identifiers, preprocessing scripts and numerical gene matrices are unavailable from the paper’s public supplements. [AJHG article](https://doi.org/10.1016/j.ajhg.2025.09.012) · [Methods and availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808971/)

## What the authors’ code computes

The authors’ released R function calculates the mean counted-allele dosage in each variant column and divides by two. For minor-allele-oriented diploid dosages, this gives MAF. The expression does not select the smaller allele frequency or remove missing values. Its C++ function computes signed Pearson correlations among the columns with Armadillo. Squaring these correlations gives the r² summarized in Figure S4. The paper names AllelicSeries 1.1.2. The corresponding public source snapshot declares version 0.1.1.2. The released functions establish the package’s numerical convention. The exact NumPy calls and missing-genotype handling used for the UKB cohort remain undocumented. [Frequency and LD expressions](https://github.com/insitro/AllelicSeries/blob/22d98b7fa1d5acd18b1f8eafa85566390ba26b76/R/generate_sumstats.R#L60-L65) · [C++ correlation](https://github.com/insitro/AllelicSeries/blob/22d98b7fa1d5acd18b1f8eafa85566390ba26b76/src/sumstats.cpp#L19-L23) · [Package version](https://github.com/insitro/AllelicSeries/blob/22d98b7fa1d5acd18b1f8eafa85566390ba26b76/DESCRIPTION#L3)

On the authors’ deposited example matrix of 100 simulated subjects and 300 variants, the verifier evaluated the original MAF and LD expressions and compiled the released C++ routine. Direct calculations from integer dosage counts and cross-products agreed for all 300 frequencies and 90,000 signed correlations. The largest absolute differences were zero and 2.05 × 10⁻¹⁵, respectively. [Example matrix](https://github.com/insitro/AllelicSeries/blob/22d98b7fa1d5acd18b1f8eafa85566390ba26b76/vignettes/vignette_data/geno.tsv) · [Numerical results](P204-STUDY-RESULTS.json)

## Published UK Biobank measurements

Supplemental Figure S4a summarizes empirical MAF distributions across roughly 17,000 genes. We located the three curve paths by matching their strokes to the legend, calibrated the log-frequency and cumulative-proportion axes from the printed ticks, and read each visible upward step. The median and other quantiles came from the first step reaching the target proportion. The curves give the following approximate values. [Supplemental Figure S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808971.1/mmc1.pdf)

| Variant class | Visible upward steps | Median MAF | Fraction with MAF ≤ 0.01% |
|---|---:|---:|---:|
| Benign missense | 1,306 | 0.00788% | 59.0% |
| Damaging missense | 1,194 | 0.00730% | 62.0% |
| Protein-truncating | 726 | 0.00613% | 70.2% |

Protein-truncating variants had the lowest median frequency. A single visible step can represent many variants. Its horizontal position gives a frequency, and its vertical size gives a cumulative proportion. The first visible frequency is approximately 2.92 × 10⁻⁶ for each class. Multiplying that frequency by twice each reported cohort size gives 0.851 and 2.28. Neither is an integer. The plot does not establish a common complete-call denominator for reconstructing variant counts. [Extracted quantiles and denominator check](P204-STUDY-RESULTS.json)

Figure S4b reports mean r² between pairs in four MAF bins. The verifier matched each of the 16 vector tile colors to the embedded 300-color legend and calibrated the legend against its five log-scale ticks. All six off-diagonal bin pairs were symmetric. Average r² within the same bin increased from approximately 0.000570 to 0.00601 across the four bins. These are between-variant means. Variant counts per bin, signed correlations and individual gene matrices cannot be recovered from the graphic. [Heatmap and color-resolution ranges](P204-STUDY-RESULTS.json)

| MAF bin | < 0.01% | 0.01% to < 0.05% | 0.05% to < 0.1% | 0.1% to 1% |
|---|---:|---:|---:|---:|
| < 0.01% | 0.000570 | 0.0000601 | 0.0000189 | 0.0000214 |
| 0.01% to < 0.05% | 0.0000601 | 0.000799 | 0.000105 | 0.0000746 |
| 0.05% to < 0.1% | 0.0000189 | 0.000105 | 0.00409 | 0.000317 |
| 0.1% to 1% | 0.0000214 | 0.0000746 | 0.000317 | 0.00601 |

The main article separately reports a mean between-variant r² of 3.4 × 10⁻⁴ and a gene-level median at or below 1.5 × 10⁻⁶. Recalculating either genome-wide statistic requires the original pair values and the authors' aggregation weights. Computing an unweighted average of the 16 colored cells would change the estimand. [Article results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808971/)

## Running the comparison

Restore and extract the pinned eight-member ZIP. The source receipt records public download URLs and checksums for every member. Use Python with PyMuPDF 1.26.5. The optional authored-code comparison also needs R, Rcpp, RcppArmadillo and a C++ compiler. The verification used the existing R 4.6.2 runtime. [Source and restore receipt](P204-STUDY-REFERENCES.json) · [Comparison script](../../../tools/literature/numpy/p204_study.py)

```sh
python tools/literature/numpy/p204_study.py references \
  docs/literature/numpy/P204-STUDY-REFERENCES.json results.json \
  --curve-points figure-s4.tsv --package-reference author-reference
```

**Skipped cohort recalculation.** Repeating the original UKB computation requires authorized access to the participants’ dosage data, analysis-specific sample and variant selections, coding and missingness rules, and the variant collapsing procedure. The retained figure results can be reproduced from the public supplement. The full 3,226-step table and its verifier have a private recovery archive. [Archive verification](P204-STUDY-ARCHIVE.json)
