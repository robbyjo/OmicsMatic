# TreeAnnotator in the reviewed papers

Two papers used TreeAnnotator to select a maximum clade credibility (MCC) tree from a Bayesian posterior sample. The numerical study check below measures the four clade ages that P041 marked in its published human mitochondrial figure. [Source audit across 250 articles](PAPERS-SOURCE-ROLES.json)

## P041 · Human mitochondrial lineages in Australia and Papua New Guinea

Silcocks, Farlow, Hermes and colleagues report BEAST 2.6.0 with an uncorrelated lognormal clock and a Bayesian skyline coalescent prior. They ran 30 million MCMC iterations, sampled every 1,000, and assessed mixing with Tracer 1.7 using an effective sample size above 200. They used TreeAnnotator for the MCC summary and ggtree for visualization. The article does not specify a standalone TreeAnnotator version, burn-in or node-height setting. [Methods](https://doi.org/10.1038/s41586-023-06831-w) · [Supplementary Note 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf)

Extended Data Fig. 10 highlights four coalescence events in three mitochondrial lineages. We measured the center of each colored ring against all seven labeled time-axis ticks in the original PDF. The intervals below cover the ring’s full width, half a pixel of sampling uncertainty and the largest calibration residual. They give the precision of reading the figure. The publication supplies no posterior age interval for these four colored markers. [Published figure](https://www.nature.com/articles/s41586-023-06831-w/figures/15) · [Measurements and calibration](STUDY-COMPARISON.json)

| Marked lineage | Age from the printed figure, thousands of years before present | Interval from figure resolution |
| --- | ---: | ---: |
| P3, older marker | 30.8 | 29.8–31.8 |
| P3, younger marker | 18.1 | 17.1–19.2 |
| N13 | 28.5 | 27.5–29.5 |
| Q2 | 24.0 | 22.9–25.0 |

All four markers fall within the approximately 35,000 years described in the caption. The P3 and N13 markers also support the main-text statement that these lineages diverged from their Papuan relatives more recently than 32,000 years ago. Repeating the measurement on the separately published, lower-resolution JPEG changed the four center estimates by at most 13.2 years. This agreement checks digitization of the same figure. Population-split estimates in Fig. 4 use a separate autosomal analysis. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/) · [Published JPEG](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_Fig15_ESM.jpg)

**Historical MCC replay is unavailable from the public materials reviewed.** The publisher supplies the article, Supplementary Information and Reporting Summary. They identify the methods and display the tree but provide neither the sampled posterior trees nor a machine-readable MCC tree or analysis configuration. The authors place sequence data, variant calls and metadata in NCI project TE53 under the NCIG Governance Framework. The study check used only the open paper and its illustrations. An original MCC recomputation would require a governance-authorized posterior tree sample and the historical summary settings. [Authors’ data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/#notes1) · [Reporting Summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM2_ESM.pdf)

## P002 · Published use

The authors report that TreeAnnotator summarized the sampled trees from their BEAST 2.6.7 analysis as the MCC tree in Fig. 4. This catalog entry records the published method only. [Article](https://doi.org/10.1038/s41586-024-08515-5)

## Repeat the P041 figure measurements

Restore the four publication files using the generation-pinned commands in the reference receipt, or use the material script to fetch the same SHA-256-verified source bytes. The comparison used Python 3.12.3 and PyMuPDF 1.25.5. It reads only the figure’s time axis and four colored markers and returns both sets of calibration residuals and estimates. [Original-file recovery](STUDY-REFERENCES.json) · [Study scripts](../../../tools/literature/treeannotator/)

```sh
python study_materials.py --refs "$REFS" --out source-manifest.json
python study_figure.py --refs "$REFS" --out figure-comparison.json
```
