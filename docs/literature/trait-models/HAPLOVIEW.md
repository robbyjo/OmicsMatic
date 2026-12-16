# Haploview regional linkage disequilibrium

**What was verified.** Both papers named Haploview without specifying a version. We compared OmicsMatic with [Broad Haploview 4.2](https://www.broadinstitute.org/haploview/haploview) on public [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase-3) genotypes. The published figures and tables were checked separately. The original METSIM, UK Biobank and GTEx cohort calculations remain unverified because their individual genotypes and exact sample selections were unavailable.

| Command | Operation | Output |
|---|---|---|
| `haploview pairs` | Native pairwise LD from a chromosome-specific diploid VCF. Select phased or unphased estimation explicitly. | `pairs.LD` and marker diagnostics |
| `haploview plot` | Draw the LD matrix with ordered marker positions and an explicit color scale and cell statistic. | SVG or PNG and tabular cell and marker data |
| `haploview call-original` | Run Broad 4.2 with local PED or HAPS and INFO files. | Original LD table and selected upstream products |

Across 16 reference panels in phased and unphased modes, all 32 direct, adapter and native LD tables matched byte for byte. The Java maps agreed with the original SVG on all 12,768 cell fills and labels under the grayscale r² settings. An independent calculation of squared correlation from phased chromosome-copy counts agreed with all 6,384 phased r² values to the printed three decimals. These totals include repeated comparisons of overlapping panels.

## P192 · TBX15 in Finnish and British men

[Figure 2D](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568758/) compares 52 markers in 6,738 unrelated Finnish men from METSIM and 6,738 unrelated men of British origin from UK Biobank. The authors used a minor allele frequency strictly above 0.05 in the GRCh38 chromosome 1 interval 118,916,565–118,942,565. The reported missense variant rs10494217 is marker 23 in both images.

| Comparison | Men | Markers | Pairs | Mean r² | Mean r² with rs10494217 |
|---|---:|---:|---:|---:|---:|
| METSIM, estimated from figure | 6,738 | 52 | 1,326 | 0.332 | 0.463 |
| UK Biobank, estimated from figure | 6,738 | 52 | 1,326 | 0.278 | 0.348 |
| Finnish reference, phased | 38 | 55 | 1,485 | 0.333 | 0.496 |
| British reference, phased | 46 | 55 | 1,485 | 0.270 | 0.327 |

The figure estimates use the gray background sampled around each cell label. Compression limits precision. We estimate 204 Finnish and 157 British cells at r² ≥ 0.8. Shifting that cutoff from 0.78 to 0.82 changes the estimates from 239 to 194 and 163 to 150. The [published high-resolution image](https://ars.els-cdn.com/content/image/1-s2.0-S0002929724003707-gr2_lrg.jpg) returned HTTP 403 during verification. We checked the previously retained public JPEG against its SHA-256 digest and cross-checked the [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568758.1/mmc2.xlsx).

The male reference panels share 55 biallelic SNPs passing the frequency threshold in both populations. Repeating the comparison with both sexes gave 57 markers shared by 99 Finnish and 91 British participants. The population means support a sensitivity comparison. The marker lists differ from the study and their row numbers cannot be aligned directly.

## P193 · XAB2 intron retention and resistin

[The study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808957/) screened GTEx genotypes with VCFtools for irQTL–GWAS pairs with **r² strictly greater than 0.8**. Haploview produced the plots. Figure 1E shows rs2335521 and rs4134826 in a dark diamond labeled **99**. The authors do not specify the printed metric, scale or palette. The label alone cannot establish an exact r².

[Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/mmc3.xlsx) contains 7,202 association rows and 1,369 distinct gene and grouped-intron events. The XAB2 resistin entry names eight irQTL SNPs linked to rs4134826. The [figure deposit](https://zenodo.org/records/15653211) contains sources for Figure 1A–C but no Figure 1E matrix. We tested the two figure variants and the nine-marker supplementary set separately.

| Population reference | Participants | Phased r² for figure pair | Proxies above 0.8 out of eight |
|---|---:|---:|---:|
| All | 2,504 | 0.799 | 3 |
| African | 661 | 0.667 | 0 |
| Admixed American | 347 | 0.872 | 5 |
| East Asian | 504 | 0.823 | 5 |
| European | 503 | 0.965 | 8 |
| South Asian | 489 | 0.261 | 0 |

The unphased fits gave the same three-decimal r² for the figure pair in each group. Other marker pairs can change with phase. The different populations give different answers to the threshold test. Reproducing the paper’s screen requires the original GTEx donor selection.

## Reproduce the population comparison

Use a private workspace. The preparation steps download public reference intervals and write individual genotypes locally. Keep those files and any runtime installations out of version control. The example assumes Linux x86-64, Python 3.12, bcftools with HTTPS support, Java 21, and a full OmicsMatic CLI JAR. Set `JAR` to its absolute path. Choose new absolute directories for `STAGE` and `BROAD`.

```sh
python3 tools/literature/haploview_original_setup.py --root "$BROAD" --with-png-jre
python3 tools/literature/haploview_study_prepare.py "$STAGE" --retrieve
python3 tools/literature/haploview_study_prepare.py "$STAGE" --retrieve --supplement
python3 tools/literature/haploview_study_run.py --stage "$STAGE" --package "$JAR" \
  --package-sha256 "$(sha256sum "$JAR" | cut -d ' ' -f 1)" \
  --original-jar "$BROAD/Haploview.jar" --original-java "$BROAD/java8u345/bin/java"
python3 tools/literature/trait_models/haploview_check.py \
  --stage "$STAGE" --out "$STAGE/independent.json"
```

The [preparation script](../../../tools/literature/haploview_study_prepare.py) uses the Phase 3 GRCh38 rsID remap and matching 2,504-person roster. Both online panel summaries and all 96 prepared files matched the previously verified reference extracts. The [runner](../../../tools/literature/haploview_study_run.py) uses preselected markers with additional quality filters disabled for comparability. The [independent check](../../../tools/literature/trait_models/haploview_check.py) requires completed panels and writes aggregate results. Run Python without optimization to retain the map checks.

The original 4.2 PNG renderer depends on older Java behavior. The [installer](../../../tools/literature/haploview_original_setup.py) verifies the JAR and can install an isolated compatible Temurin 8u345 runtime. Use the older runtime only for the trusted original program. OmicsMatic itself runs on current Java. The comparison uses original SVG output and native SVG and PNG.

## Optional figure and table checks

The [published figure verifier](../../../tools/literature/haploview_study_figures.py) uses PyMuPDF 1.26.5, NumPy 1.26.4 and SciPy 1.13.1. It expects the high-resolution P192 image and supplement as `P192-large.jpg` and `P192-s.xlsx`, and the [P193 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/PMC12808957.1.pdf), Table S2 and deposited archive as `P193.pdf`, `P193-s2.xlsx` and `P193-figures.tar.gz` under `STAGE`.

```sh
python3 tools/literature/haploview_study_figures.py "$STAGE"
python3 tools/literature/haploview_study_compare.py "$STAGE" "$JAR"
```

If the exact image or deposit is unavailable, skip the two optional commands. The public population checks above work independently.

## Warnings and recovery

- **SKIP3** means a required input or original runtime is unavailable. Restore the VCF or the verified 4.2 installation before retrying. The CLI withheld LD output on the missing-file tests.
- **FAIL2** means the analysis or comparison failed. Verify the chromosome, marker order and phase choice. Use `phased` only when phase is known. Retry in a fresh directory.
- **Completed with warnings** can indicate excluded markers. A test with one added multiallelic record excluded that marker and retained the valid LD results. Inspect `analysis-status.json`, `WARNINGS.md` and the reported marker list before interpreting the plot.
