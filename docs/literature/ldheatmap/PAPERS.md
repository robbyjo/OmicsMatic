# Pairwise linkage disequilibrium in the Taiwan Biobank study

Chen and colleagues used LDheatmap in R to visualize pairwise r² among selected variants. The array analysis included 72,635 participants, and the whole-genome sequencing analysis included 1,487. The methods describe 800-kb candidate-centered sequencing windows. Figure 3A shows the BRCA1 array heatmap in a nominal 600-kb window, and Supplementary Figure S9A gives a 300-kb array window around BRCA2. The article specifies GRCh38 and gives no LDheatmap version. The fixed-corpus review verified 250 article XML hashes and found one direct software attribution. [Article and figures](https://doi.org/10.1016/j.ajhg.2026.07.002) · [Verified methods passage](SOURCE-ROLES.json)

## Released matrices

The authors released eight labeled square matrices. Each had symmetric r² values and missingness, matching row and column marker names, and unit diagonals. The table counts each unordered pair once per matrix. All 175 pairs in the three candidate matrices matched their corresponding values in the regional array matrices. [Author release](https://github.com/jlian121/ongoing-selection/tree/84153d705393aae3dab1ac2c62fe8265717fea89/summary_stats/LD_iSAFE) · [Numerical audit](STUDY-MATRICES.json)

| Region and data | Markers | Finite pairs | Missing pairs | First-to-last marker span |
| --- | ---: | ---: | ---: | ---: |
| BRCA1 candidate array markers | 17 | 136 | 0 | 72,932 bp |
| BRCA1 regional array | 147 | 10,694 | 37 | 583,642 bp |
| BRCA2 candidate array markers | 9 | 36 | 0 | 25,387 bp |
| BRCA2 regional array | 182 | 16,380 | 91 | 287,544 bp |
| BRCA2 regional WGS | 586 | 171,405 | 0 | 796,240 bp |
| MLH1 candidate array markers | 3 | 3 | 0 | 40,616 bp |
| MLH1 regional array | 129 | 8,255 | 1 | 764,709 bp |
| MLH1 regional WGS | 464 | 107,415 | 1 | 789,972 bp |

WGS marker IDs encode chromosome and position. All array markers mapped uniquely in the study's genome-wide likelihood-ratio-test table. Two BRCA1 and six BRCA2 pairs of distinct array markers share a physical position. Their indices and cells remain distinct. The released table contains 509,816 data rows, while the article reports 509,817 tested variants. The public table supplied every array coordinate needed here. [Genome-wide marker table](https://github.com/jlian121/ongoing-selection/blob/84153d705393aae3dab1ac2c62fe8265717fea89/summary_stats/TWB_LRT_results_all_variants.csv)

The authors also released three single-variant r² and iSAFE tables. For MLH1, the array summary independently locates rs7631605, and all 464 entries in its WGS matrix row match the separate vector. For BRCA2, rs61947058 lacks an array-summary row. Using the WGS vector's sole r² = 1 position as its putative anchor matches all 586 entries. BRCA1 has a 397-row WGS anchor vector. Its released regional square matrix comes from the genotyping array. [Anchor checks](STUDY-MATRICES.json)

## Verification against the original software

Both packaged commands processed the eight matrices with physical coordinates, downward triangles and a specified nine-color yellow-to-red palette. The upstream runtime used R 4.6.2 and LDheatmap 1.0.6. Both numerical outputs matched the source at all 314,324 finite pairs and preserved 130 missing pairs. All 314,454 native SVG cell fills agreed with the corresponding upstream grob colors, including 130 uncolored cells. Every one of the 1,537 physical marker connectors matched its coordinate. All eight original PDFs had one page. The palette was chosen for this comparison. [Paired comparisons](STUDY-COMPARISON.json) · [Cell-level verifier](../../../tools/literature/ldheatmap/study_compare.py)

**Published figures.** We located the heatmap triangles in the PDF images for Figures 3A, S9A, S9B, S10A and S10B from source pixel colors and geometry. We measured the green-channel intensity at the centers of all 314,149 finite pairs drawn in those figures. Higher r² appears darker on the printed pale-yellow-to-red scale. In all five panels the median green intensity for r² > 0.5 was lower than for r² < 0.1. Correlations across all finite cells ranged from −0.573 to −0.941. Rasterization and compression limit per-cell precision. The authors' exact palette and native plotting script were unavailable in the frozen repository. [Figure-level results](STUDY-FIGURES.json) · [PDF comparison](../../../tools/literature/ldheatmap/study_figures.py)

## Reproduce the comparisons

The reference inventory contains eleven regional CSVs, the genome-wide coordinate table, the article PDF and the supplement PDF. Each entry gives its source URL, GCS generation, byte size, SHA-256 and CRC32C. The scripts regenerate the marker maps and software-rendered outputs from those verified objects. The project retains the public inputs and aggregate comparisons. Temporary renders and numerical copies can be regenerated. [Reference inventory](STUDY-REFERENCES.json)

```sh
python3 tools/literature/ldheatmap/study_references.py --out refs \
  --restore docs/literature/ldheatmap/STUDY-REFERENCES.json
python3 tools/literature/ldheatmap/study_matrices.py --refs refs --out controls
python3 tools/literature/ldheatmap/study_render.py --refs refs --controls controls \
  --library "$LDHEATMAP_LIBRARY" --jar "$OMICS_JAR" --out rendered
python3 tools/literature/ldheatmap/study_compare.py --refs refs --controls controls \
  --rendered rendered --jar "$OMICS_JAR" --out study-comparison.json
python3 tools/literature/ldheatmap/study_figures.py --refs refs --out figure-comparison.json
```

Use Poppler's `pdfinfo` for the generated PDFs. The published-figure comparison also needs Poppler's `pdfimages`, NumPy and Pillow. Missing pairs have no numerical estimate. Calculating LD from the original Taiwan Biobank participants or checking per-pair sample sizes requires authorized individual-level genotypes through the Taiwan Biobank Data Access Committee. [Study data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504339/) · [Taiwan Biobank](https://www.twbiobank.org.tw/)
