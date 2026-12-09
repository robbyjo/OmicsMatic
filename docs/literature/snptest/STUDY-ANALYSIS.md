# Checking P107’s published cohort results

P107’s Supplementary Figures 25–53 report forest plots across European cohorts for 29 lead variants. They print minor allele frequencies and rounded P values alongside graphical odds ratios and 95% confidence intervals. Figures 25 (HP1BP3) and 43 (DDHD1) were inspected at their original raster resolution. They supply cohort-specific results from EADB, EADI and Bonn with the SNPTEST attribution established independently from Supplementary Table 2. Bonn has no plotted ε44 estimate in these figures. The age-sensitivity analysis uses author-printed values; the effect-size check uses the original raster geometry. [Supplementary figures, PDF pp. 17 and 35](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/41588_2026_2713_MOESM1_ESM.pdf) · [Public study source roles](PAPERS.md)

## Sensitivity to age adjustment

The two loci provide 16 paired comparisons of the adjusted and no-age SNPTEST results. For example, at DDHD1, EADI’s ε44 group had a printed minor allele frequency of 0.3772 and P values of 0.069 (age adjusted) and 0.047 (age omitted). This was the only pair crossing the nominal 0.05 level in this bounded check. In Bonn’s ε33 group the corresponding P values were 0.013 and 0.0075, with minor allele frequency 0.3993. The paper used a substantially smaller genome-wide significance threshold, 2.5 × 10⁻⁸. Rows are assigned to the stratum shown in the panel heading, because some no-age labels display an ε44+ε43 suffix in other panels. Each cohort row, frequency, P and source image coordinate is retained. [Cohort-specific figure values](STUDY-FORESTS.json)

## Independent fixed-effect pooling

We calibrated each fully labeled horizontal axis from its printed tick labels and positions, read the square marker and both ends of each confidence interval, and converted the distances to the natural-log odds scale. The approximate standard error was the interval width divided by 2 × 1.95996. An inverse-variance weighted mean then pooled the available primary cohort estimates. The paper’s displayed meta marker did not enter either the axis calibration or the pooling calculation. We omitted duplicate no-age rows and did not infer an odds-ratio scale for the two upper ε43+ε44 panels, whose numeric axis labels are clipped.

| Locus | APOE stratum | Contributing cohorts | Reconstructed pooled OR | Published meta marker, digitized OR | Difference in source pixels |
| --- | --- | ---: | ---: | ---: | ---: |
| HP1BP3 | ε33 | 8 | 1.031 | 1.026 | 0.238 |
| HP1BP3 | ε44 | 6 | 1.024 | 1.018 | 0.162 |
| DDHD1 | ε33 | 8 | 1.021 | 1.019 | 0.162 |
| DDHD1 | ε44 | 7 | 0.940 | 0.927 | 0.467 |

The two SNPTEST-attributed ε44 cohorts and three ε33 cohorts can also be pooled separately. Their descriptive subset estimates are in the result file. Reconstructing the publication’s full pooled marker requires the other cohorts in the corresponding figure. One source pixel changes the odds ratio multiplicatively by 1.012–1.037 across these four axes. The graphical precision is insufficient for recovering exact original betas and standard errors. [Numerical results, source pixel hashes and bounds](STUDY-FORESTS.json)

## Reproduction

Restore the PDF, workbook and author ZIP with their three generation-specific commands in `STUDY-REFERENCES.json` into a directory named `sources`. The figure parser was run with Python 3.12 and pypdf 5.9.0. The workbook parser requires openpyxl. Both read original inputs without extracting any participant-level data. [Source checksums and restoration commands](STUDY-REFERENCES.json)

```bash
python3 tools/literature/snptest/study_cohorts.py sources cohorts.json
python3 tools/literature/snptest/study_forest.py \
  sources/41588_2026_2713_MOESM1_ESM.pdf forests.json
```
