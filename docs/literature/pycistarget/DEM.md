# Differential enrichment of precomputed motif scores

`pycistarget dem` compares the score distribution of each supplied motif between a foreground and a background set of regions. Its inputs can come directly from a human cisTarget CRM score database after regional mapping. The command reports every motif tested, the multiplicity-adjusted significance within each contrast, and the foreground regions exceeding the specified score cutoff for selected motifs. [DEM methods](https://pycistarget.readthedocs.io/en/stable/tools.html) · [SCENIC+ study](https://doi.org/10.1038/s41592-023-01938-4)

```text
omicsmatic pycistarget dem --scores scores.tsv.gz --regions groups.tsv --out tissue-dem
```

The first column of `scores.tsv` is `region_id`. Subsequent columns contain finite, nonnegative numerical scores with unique motif IDs as headers. Each selected region must have one score row. Use scored regions and their coordinates from the same assembly and database release. The command accepts TSV or gzipped TSV.

The membership table contains `contrast`, `group` and `region_id`. Group names are `foreground` and `background`. For each contrast Java consolidates repeated memberships within each group. A database region present in both supplied groups contributes once to each distribution. The run manifest reports how many IDs were shared. Distinct source genomic intervals can map to the same database region. Both effective groups must contain at least one region. Supply the actual mapped and sampled region memberships for the comparison. The output `groups.tsv` records which regions were used. The foreground count, background count and size of the tested motif family determine the statistical population. A subset of motifs defines a smaller multiple-testing family.

## Statistics and interpretation

| Option | Default | Interpretation |
| --- | ---: | --- |
| `--p-adjust` | `bh` | Adjust across all motif P values in each contrast using Benjamini–Hochberg. Use `bonferroni` for the correction described in the published methods. |
| `--adjpval-thr` | 0.05 | Maximum adjusted two-sided P value for selection. |
| `--log2fc-thr` | 0.5 | Minimum log2 foreground/background ratio of arithmetic means, adding 10⁻¹² to each mean before forming the ratio. |
| `--mean-fg-thr` | 0 | Minimum mean foreground score for selection. |
| `--motif-hit-thr` | 3 | Report the foreground regions scoring above this fixed threshold for a selected motif. |

For the two-sided Wilcoxon rank-sum statistic, equal observations contribute half a pair. The normal approximation uses the unadjusted rank-sum variance and has no continuity adjustment. The pinned 1.0a2 calculation subtracts the positive normal CDF from one before doubling. Consequently a very small P value can round to zero. Mean foreground score and log2 fold change determine the enrichment direction. `statistics.tsv` contains both means, the log2 fold change, z statistic, unadjusted and adjusted P values, selection status, and fixed-threshold hit count. `hits.tsv` contains the selected motif, original region ID, and score for each foreground hit. Empty contrasts or missing scores fail with an actionable field or region identifier. Zero selected motifs produce a complete statistical table and a warning. [SciPy rank-sum reference](https://docs.scipy.org/doc/scipy-1.11.4/reference/generated/scipy.stats.ranksums.html)

P008's epithelial and mesenchymal notebooks specified a 500-region maximum background, log2-fold-change threshold 0.5 and fixed hit threshold 3. The notebook runs use both the all-region and promoter-excluded branches. The saved P008 methods do not identify the pycisTarget package version. The existing SCENIC+ comparator observed that the unbalanced background branch in its pinned implementation can retain more than the requested cap. Record the effective region IDs when comparing implementations. [Study](https://doi.org/10.1038/s41586-025-09875-2) · [Author notebooks](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/analyses_for_figures/figures_3_4_M%C3%BCllerian_Wolffian_regionalisation/TF_inference_scenicplus) · [Prior SCENIC+ controls](../SCENICPLUS_MOTIF_WORKFLOWS.md)

Numeric inputs are parsed in double precision. The implementation writes a temporary binary score index containing only the effective region rows, evaluates motifs in bounded-size blocks, and deletes the index. The output directory must be new. A missing input produces **SKIP3**; a malformed or incomplete matrix produces **FAIL2**. Review `WARNINGS.md` and `analysis-status.json` in that run directory.

## Validation on reconstructed human Topic1 regions

The corrected executable reproduced all original selected motif IDs and every foreground motif–region hit across four donor-derived human contrasts. SciPy independently checked both means, log2 fold change, rank statistic, P value and adjusted P value for all 5,876 motifs in each contrast. Topic1 was reconstructed for one donor in each tissue. The authors' full-cohort enrichment output was unavailable for comparison. [Numerical receipt](DEM-VALIDATION.json)

| Tissue and region selection | Foreground database regions | Background database regions | IDs in both groups | Selected motifs | Motif–region hits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Epithelium, all regions | 5,377 | 613 | 0 | 20 | 14,569 |
| Epithelium, promoters excluded | 3,946 | 31,354 | 1 | 4 | 1,757 |
| Mesenchyme, all regions | 4,749 | 668 | 0 | 0 | 0 |
| Mesenchyme, promoters excluded | 2,683 | 41,197 | 4 | 0 | 0 |

The largest absolute difference from an enriched original log2 fold change was 3.04 × 10⁻¹⁰ after decimal exchange of the binary32 scores. Across all 23,504 tested motif rows, the largest absolute difference in adjusted P values against the independent numerical check was 1.81 × 10⁻¹⁴. Both mesenchyme results retain every unselected motif. [Complete-table archive verification](DEM-STUDY-ARCHIVE.json)

In a separate 12-motif control, the original implementation selected five motifs and 80 foreground hits at the P008 settings. A fixed score of exactly 3 contributed zero hits at a threshold of 3. A motif whose adjusted P, log2 fold change and foreground mean were all exactly at their respective cutoffs remained selected, with 32 foreground hits. The published methods describe Bonferroni adjustment. These controls identify Benjamini–Hochberg as the adjustment used by the pinned 1.0a2 software. [Source methods](https://pycistarget.readthedocs.io/en/stable/tools.html) · [Independent comparison](../../../tools/literature/pycistarget/check_dem.py)
