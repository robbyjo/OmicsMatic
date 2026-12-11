# Harmony microscopy in three studies

| Paper | Reported image measurement | Evidence available for checking the result |
| --- | --- | --- |
| P046, *Nature* | Opera Phenix Plus, 20× water objective, built-in Harmony, version unspecified. Nuclei were identified with a common Ki67 intensity threshold of 0.30. Relative spot intensity above 0.105 defined a punctum. A nucleus with at least one punctum was classified as Ki67 positive. Each cell also had a mean GFP measurement. | Fig. 5f groups the positive-cell percentage by GFP quartile. Extended Data Fig. 10e reports five independent differentiations per condition. The study directs raw-data requests to controlled NeMO access. Its 11 public supplementary tables and the two FACS-gating TIFFs do not supply the original microscopy channels, nuclear labels or paired cell/punctum table. **Original image analysis skipped.** Reproduction would require authorized cell-level measurements or images, masks and the matching Harmony settings. [Paper](https://doi.org/10.1038/s41586-026-10987-6) · [Authors’ code](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts) |
| P113, *Nature Genetics* | PerkinElmer Phenix microscopy and quantitative image-based cytometry with **Harmony 4.8**. Background correction, nuclear segmentation and removal of border objects preceded measurement of nuclear signals. The method describes mean, sum and median signal per nucleus, with subsequent plotting in R. | Four journal source tables supply cell-level fluorescence measurements for Extended Data Figs. 1a, 4a, 7b and 9b. Those values permit direct checks of the distributions the figures summarize. The tables contain no raw pixels or segmentation masks. [Paper and source data](https://doi.org/10.1038/s41588-025-02404-x) |
| P220, *AJHG* | Opera Phenix and **Harmony 4.9** measured whole-well mean cytoplasmic BODIPY fluorescence in differentiated human adipocyte cultures. Fig. 4a describes six biological replicates per condition, processed together. | Table S13 reports normalized fold changes, sample sizes including the Cas9 controls, and two-sided p-values. The authors’ notebook retains regression results and an excluded well. Its processed input-well CSV is absent from the pinned repository. The three cited Zenodo deposits contain genetic association or transcriptomic data. **Original image analysis and raw-well regression skipped.** [Paper](https://doi.org/10.1016/j.ajhg.2025.08.013) · [Pinned authors’ notebook](https://github.com/lindgrengroup/obesity_hwat/blob/034b85268c7c08868ce12a669bba9acf72a3c1a3/python/obesity_hwat/bmrc-plot_hwat_results.ipynb) |

## P113 nuclear intensities

| Source panel | Unit and grouping | Rows | Groups per metric |
| --- | --- | ---: | ---: |
| Extended Data Fig. 1a | Mean nuclear RAD21–GFP intensity by treatment and time point | 6,000 | 6 |
| Extended Data Fig. 4a | Mean nuclear CTCF–GFP intensity by treatment and time point | 6,000 | 6 |
| Extended Data Fig. 7b | Mean Alexa 568 signal by cell line and treatment | 19,055 | 4 |
| Extended Data Fig. 9b | Two channels, GFP and ALFA, by treatment and replicate | 12,000 | 12 |

OmicsMatic checked 43,055 deposited rows from four tables, 55,055 individual channel measurements and 40 group summaries. The independent reader checks each observation and source-record number, then counts missing values and compares count, sum, mean, median, minimum and maximum per group. All released values were present. Figure 9b supplies both channels for each nucleus, so its two projections share the same 12,000 input rows. Treatment and replicate labels stay attached to the observations. [Independent measurements](STUDY-RESULTS.json) · [Packaged verification](STUDY-PACKAGED.json)

For example, in Extended Data Fig. 1a the median GFP signal in the IAA group was 1,330.52 at time zero and 60.33 at time four, with 1,000 cells in each group. In Extended Data Fig. 7b the mutant control group contained 3,727 nuclei and had a median of 1,584.7, compared with 3,616 nuclei and a median of 299.24 for the mutant dTAG13 group. These are distributions across measured nuclei, and the number of nuclei does not estimate the number of independent experiments. [Extended Data Fig. 1a measurements](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-025-02404-x/MediaObjects/41588_2025_2404_MOESM7_ESM.txt) · [Extended Data Fig. 7b measurements](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-025-02404-x/MediaObjects/41588_2025_2404_MOESM10_ESM.txt)

## P220 published lipid assay

The independent reader aligns text by printed row on page 18 of supplemental Document S1. It compares every contrast in Table S13 with the authors’ saved batch-one, differentiated-cell regression output. The normalized intercept plus the condition coefficient gives the reported fold change. The reader also computes a two-sided t probability from the displayed coefficient, standard error and residual degrees of freedom, allowing for their printed precision. The 13 contrasts agreed for fold change, sample size and p-value. The Cas9 baseline has fold change 1 and no test.

For SLTM, the notebook identifies well L21 at fold change 1.618245 with Cook’s distance 0.86505. The paper rounds those to 1.618 and 0.865. Its post-exclusion table gives fold change 0.514, sample size 11 across the two groups and p = 0.000191. The other contrasts each use 12 observations across the two groups. An independent fit to the original wells would require the missing well-level input. [Supplemental Document S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696503/bin/mmc1.pdf) · [Comparison of all 13 contrasts](STUDY-RESULTS.json)

## Repeat the comparisons

Use the `restore` commands in the reference receipt to restore the nine original objects into an empty directory. Each command selects the verified GCS generation. Set up PyMuPDF 1.26.7 in an approved environment for the PDF comparison. The packaged nuclear-intensity comparison uses only Python’s standard library and the application JAR. Use fresh output paths. [Public sources and SHA-256](STUDY-INPUTS.json) · [Generation-pinned restore commands](STUDY-REFERENCES.json)

```sh
python tools/literature/harmony-imaging/published_measurements.py raw results.json \
  --inputs docs/literature/harmony-imaging/STUDY-INPUTS.json

python tools/literature/harmony-imaging/published_packaged.py --raw raw \
  --java /path/to/java --jar /path/to/omicsmatic.jar --work new-qc \
  --inputs docs/literature/harmony-imaging/STUDY-INPUTS.json --out packaged.json
```
