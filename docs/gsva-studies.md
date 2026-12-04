# GSVA pathway scores in four published studies

## Human T-cell RNA-seq

Extended Data Fig. 10a reports one GSVA score for each of 12 public RNA-seq samples from three donors. The deposited worksheet identifies every sample by its GEO accession. The paper specifies GSVA 1.40.1, a Poisson kernel, and gene-set size limits of 10 and 6,000. The authors’ R script passes variance-stabilized expression to a `SummarizedExperiment` with one assay named `counts`. [Study](https://doi.org/10.1038/s41586-024-08314-y) · [Archived analysis script and sample metadata](https://doi.org/10.5281/zenodo.13924126) · [Published score worksheet](https://pmc-oa-opendata.s3.amazonaws.com/PMC11754113.1/41586_2024_8314_MOESM17_ESM.xlsx)

The historical preprocessing recovered the reported 797-gene signature. All 797 members were present in the 22,771-gene scoring matrix. The direct run with the original software reproduced all 12 published scores to nine decimal places. The maximum absolute difference was 4.89 × 10⁻¹⁰. [Historical comparison](literature/gsva/P032-HISTORICAL.json)

The packaged command also reproduced all 12 worksheet scores to nine decimal places. Its scores matched the separate original R run exactly. [Packaged comparison](literature/gsva/P032-COMPARISON.json)

### Reproduce the T-cell comparison

Restore the four published files into a directory called `sources` using the generation-specific commands in the reference record. `p032_sources.py` verifies checksums, extracts the published sample scores and compares the workbook labels with the authors’ separate metadata file. Use Python 3.11 or newer. The R replay checks the historical package versions before it fits the expression data. [Reference recovery](literature/gsva/P032-REFERENCE-GCS.json) · [Source checks](literature/gsva/P032-SOURCES.json)

```sh
python3 tools/literature/gsva/p032_sources.py --source sources --out prepared
Rscript --vanilla tools/literature/gsva/p032_gsva.R \
  sources/GSE174279_raw_counts_GRCh38.p13_NCBI.tsv.gz prepared historical historical
python3 tools/literature/gsva/verify_p032.py \
  --source prepared --original historical --out direct-comparison.json
```

To check the OmicsMatic command on the same expression matrix, run the following commands with a JAR that includes `gsva-score`.

```sh
java -jar omicsmatic.jar gsva-score --edition 1.40.1 --kernel Poisson \
  --input-class summarized-experiment --min-size 10 --max-size 6000 \
  --matrix historical/expression.tsv --gene-sets historical/signature.gmt --out packaged
python3 tools/literature/gsva/verify_p032.py --source prepared --original historical \
  --package packaged --jar omicsmatic.jar --out packaged-comparison.json
```

Use new output directories and keep the sample order from the archive. The original script filename refers to an earlier figure number. The published worksheet and final article place this analysis in Extended Data Fig. 10a. The method uses the historical kernel-based `gsva` operation. The adrenal paper has its own bulk signature scoring procedure in corto. [Adrenal scoring comparison](corto-ssgsea.md)

## Human liver scar-associated macrophages

Figure 7c compares two macrophage expression signatures across 67 conditions. The authors’ archived analysis uses the modern `gsvaParam` interface and a maximum set size of 2,000. Its two 100-gene sets come from opposite ends of the signed human differential-expression results in Supplementary Table 11. Supplementary Table 15 reports mouse transcription-factor motifs. The authors normalized the microarray probes, applied their sample exclusions, collapsed probes by gene and summarized replicate arrays by condition. The reconstruction retained 314 of the 384 public arrays, yielding 19,262 gene features. Of the two 100-gene signatures, 88 and 77 members respectively matched the resulting matrix. [Archived analysis code](https://zenodo.org/records/21997255) · [Study](https://doi.org/10.1038/s41588-026-02774-w)

The historical GSVA version, numeric figure table and full condition-order file are unavailable. GSVA 2.6.15 on the reconstructed matrix selected a Gaussian kernel with the authors’ automatic setting. Published heatmap colors support an approximate numerical comparison. The independent comparison preserves the printed group labels and compares the remaining rows without assigning condition names. The packaged and direct runs produced byte-identical tables for all 134 scores. For the three groups identified by printed labels, the two signature means agreed in direction and differed by 0.0010–0.0189 score units from the digitized means. Each pixel in the plotted legend represents about 0.0081 score units. [Original and packaged liver comparisons](literature/gsva/P087-STUDY.json) · [Public original files and restoration](literature/gsva/P087-REFERENCES-GCS.json)

## Breast cancer and mouse colitis

The breast cancer study used GSVA to compare expression signatures in matched pre- and post-intervention tumors. Figure 3g reports Spearman correlations of −0.69 for glucocorticoid receptor activity versus E2F and −0.70 versus G2M. Both reported P values are below 2.2 × 10⁻¹⁶. Extended Data Figure 4b reports paired Wilcoxon P values of 0.0018 for glucocorticoid receptor activity and 0.012 for progesterone receptor activity. **Repeating the expression analysis requires approved EGA access** to EGAS00001004944. The public source workbook omits these panels. [Breast cancer study](https://doi.org/10.1038/s41586-025-09869-0)

The mouse colitis study reported GSVA on SCT-normalized spatial expression with mouse Hallmark sets of at least five genes. The authors scaled the scores before estimating cluster contrasts. Supplementary Table 2 supplies 331 cluster–pathway contrasts covering 16 clusters and 26 pathways. Figure 2g displays six clusters and six pathways. The colors in all 36 panel cells agreed with the table, including 18 positive directions, two negative directions and 16 gray cells. Ten of the 331 reported rows have an adjusted P value of at least 0.05. An omitted table entry cannot be interpreted as a measured zero spot score. [Mouse colitis study](https://doi.org/10.1038/s41588-026-02673-0) · [Complete published contrast table](literature/gsva/P165-SUPP-TABLE2.tsv) · [Printed values and figure checks](literature/gsva/P020-P165-PUBLISHED-ENDPOINTS.json)
