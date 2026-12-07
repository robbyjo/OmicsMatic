# Meta-SAIGE in the UK Biobank and All of Us study

Park and colleagues developed Meta-SAIGE for rare-variant gene tests across cohorts. In the European-ancestry analysis, each biobank supplied single-variant score statistics and a sparse LD matrix. The study used three functional annotations at three minor-allele-frequency cutoffs, combined the tests within each gene, and examined 83 binary phenotypes. The public Zenodo release contains the resulting gene-mask tables. Repeating the cohort-level tests would also require the contributing cohorts’ score and LD files. [Paper](https://doi.org/10.1038/s41588-025-02403-y) · [Authors’ analysis notebook](https://github.com/leelabsg/MetaSAIGE_code/blob/66facc72957d71185f198a18f9ea4f3c6a4d62b4/3_AllofUs_UKB_Analysis/3_2_AllofUs_UKB_Analysis.ipynb) · [Public results](https://zenodo.org/records/17292561)

## What each source supports

| Source and selection | Gene–phenotype pairs with P < 2.5 × 10⁻⁶ | P < (2.5 × 10⁻⁶)/83 | Shared with the 237 Supplementary Table 4 pairs at the first threshold |
|---|---:|---:|---:|
| Article text | 237 | 150 | — |
| Supplementary Table 4, thresholded from full-precision cells | 237 | 152 | 237 |
| Figure 5a source data, thresholded as published | 237 | 152 | 237 |
| Zenodo, reported `cauchy` rows | 228 | 141 | 211 |
| Zenodo, original CCT applied to admissible deposited component rows | 254 | 157 | 235 |

The 83 archived files contain 14,835,572 rows and 1,500,955 distinct phenotype–chromosome–gene tests. Each gene has a reported Cauchy P value. There are 55,563 gene–phenotype tests with fewer than nine component masks. Both the exact cross-phenotype cutoff and the article’s rounded 3.0 × 10⁻⁸ give 152 associations in Supplementary Table 4. Its heading says 273. Counting the rows gives 237, with the same keys in its extra worksheet and the Figure 5a source. The stated estimated FDR formula gives 0.01751. [Supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695641.1/41588_2025_2403_MOESM4_ESM.xlsx) · [Figure 5 source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695641.1/41588_2025_2403_MOESM8_ESM.xlsx) · [Counts and source-specific differences](STUDY-COMPARISON.json)

**Warning about mask recombination.** The deposit contains **435,750 component values greater than one**. The original R CCT rejects the **313,815** gene–phenotype tests containing these values. Their reported Cauchy rows remain available to scan. For the admissible component masks, the release source can write an adjusted SKAT-O result to the mask row while passing the internally retained SKAT-O P value into the Cauchy combination. Recombining archived masks therefore answers a different question from scanning the archived combined column. For example, colorectal cancer and *APC* give 4.77688 × 10⁻¹¹ in the archived Cauchy field and 5.39213 × 10⁻¹² from its adjusted mask rows. The second value also appears in Supplementary Table 4. [Original mask and CCT code](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/R/MetaSAIGE.R#L334-L359) · [Per-phenotype results](STUDY-COMPARISON.json)

Use `meta-saige scan-results` for a threshold scan of the deposited Cauchy P values. Use `meta-saige combine-masks` to combine the supplied component values, and inspect its invalid-mask diagnostics. To reproduce the internal SKAT-O inputs for a particular historical combination, obtain the corresponding score/LD inputs, annotations and analysis version from the data custodians. The authors’ notebook includes a broader list of 91 phenotype entries (90 distinct). The final 83 result file names agree with the 83 traits in Supplementary Table 3, including PheCodes with leading zeros. [Analysis workflow](https://zenodo.org/records/17292474) · [Input restoration](STUDY-REFERENCES.json)

## Packaged Java validation

The packaged scan recovered all 228 deposited exome-wide associations and all 141 cross-phenotype associations, with every deposited gene-level P value accounted for. For the 1,187,140 groups the original R CCT accepts, all Java results agreed within a maximum relative difference of 1.13 × 10⁻¹⁴. Of those, 1,176,484 were bit-identical. Both thresholds gave the same classification for every admissible group. The original and Java rejected the same 313,815 groups. Every one of the 435,750 rejected mask values retained its exact original text and phenotype, chromosome, gene and mask in both commands’ diagnostics. [Original R versus Java](STUDY-PACKAGED.json) · [Full diagnostic comparison](STUDY-DIAGNOSTICS.json)

## Independent checks on the paper’s figures

- Of the 237 associations in the main supplement sheet, 111 were significant only in UK Biobank, 17 only in All of Us, 29 in both, and 80 in neither cohort individually. The figure data and the workbook’s extra copy change one row for *JAK2*, PheCode 200. Its UK Biobank P is 1.41365 × 10⁻¹⁶⁰ in the main sheet and 0.264211 in the extra copy. Figure 5a therefore gives 139 UK Biobank associations while the main sheet gives 140. Both give 46 for All of Us and 80 for neither.
- The main table independently gives seven significant phenotypes each for *TTN* and *PKD1*, and five each for *CHEK2*, *TET2* and *SRSF2*. The two full chart sheets for type 2 diabetes and colorectal cancer contain 35,998 plotted rows covering 35,986 distinct phenotype–chromosome–gene keys. Twelve extra plotted rows arise from repeated genes with separate genomic positions. Every plotted row participates in the comparison.
- Supplementary Table 6 lists eight type 2 diabetes associations and five colorectal cancer associations significant in the European analysis. The cross-ancestry column retains those signals and adds *RPL29P11* for colorectal cancer (European P = 1.68645 × 10⁻⁵, cross-ancestry P = 1.02992 × 10⁻⁶). These are checks of the published summary table. A fresh cross-ancestry test requires the four contributing cohorts’ inputs. [Figure and table comparisons](STUDY-COMPARISON.json)

## Reproduce the study check

Restore the immutable reference generations listed in the study manifest, including every `meta_*_all.txt` file, both workbooks and the notebooks. The independent comparison uses Python 3, the original release’s R CCT and R’s data.table package. The output TSVs below contain every real gene–phenotype test. Use a private work directory with sufficient space. [Verified reference files](STUDY-REFERENCES.json) · [Original runtime and restoration](ORIGINAL.md)

```sh
python3 -B tools/literature/meta-saige/study_compare.py \
    --refs "$REFS" --out study-comparison.json --expected independent-gene-tests.tsv
Rscript --vanilla tools/literature/meta-saige/study_cct.R \
    "$META_SAIGE_RUNTIME/R/MetaSAIGE.R" "$REFS" upstream-functions-full.tsv
python3 -B tools/literature/meta-saige/study_packaged.py \
    --jar "$OMICS_JAR" --refs "$REFS" --independent independent-gene-tests.tsv \
    --upstream upstream-functions-full.tsv --work new-run --out packaged-comparison.json
python3 -B tools/literature/meta-saige/study_diagnostics.py \
    --refs "$REFS" --scan new-run/scan --combine new-run/combined --out diagnostics-comparison.json
```
