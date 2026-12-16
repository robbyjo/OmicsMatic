# LocusZoom for human regional associations

OmicsMatic draws SVG regional association plots in Java. A separate adapter runs the original [LocusZoom Standalone 1.4](https://genome.sph.umich.edu/wiki/LocusZoom_Standalone) Python and R software to produce a PDF. Both routes use existing association results. The regional plots do not calculate associations, infer causal variants, estimate colocalization probabilities or recover cohort LD.

**Scope of the comparison.** The [catalog](../catalog-20261215/tool-uses.tsv) contains 12 observations across 11 papers. Three methods sections explicitly identify the software. Eight other papers name LocusZoom plots in figure captions, results or supporting material. The public comparisons below cover three measured panels from two of the methods papers.

## Studies that identify software use

| Paper | Reported operation | Scope |
|---|---|---|
| [R034, metabolic biomarkers](https://doi.org/10.1038/s41586-024-07148-y) | The methods identify version 1.4 for regional association plots. | Checked 276 panel labels and the first alanine plot against its released statistics. |
| [R040, gene–environment interactions](https://doi.org/10.1038/s41586-025-10054-6) | The authors plotted regional interactions. The [reporting form](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf#page=1) identifies 1.4. | Checked two UKB1 interaction panels near ALPL. |
| [P203, brain QTLs](https://doi.org/10.1016/j.ajhg.2024.09.001) | The authors used LocusZoom to visualize regions in a colocalization analysis. | Version and plotting settings unspecified. Supply the study or trait summary for each plot. The PP4 criterion belongs to the statistical analysis. |

## Additional evidence from named plots

These passages establish the plotted quantities. They leave the exact executable, version and settings unspecified. Each analysis, trait or ancestry requires its own input and, where applicable, matched LD. These panels were cataloged without rerunning the studies.

| Paper and evidence | Regional signal | What to supply or keep separate |
|---|---|---|
| [P072, supporting plots](https://doi.org/10.1038/s41588-023-01584-8) | Parkinson disease at known European and novel loci. | Draw separate MR-MEGA, random-effects, fixed-effects and European-only summaries. |
| [P073, Fig. 5j](https://doi.org/10.1038/s41588-024-02019-8) | HNRNPLL cis-eQTLs for naive and effector-memory CD4+ T cells. | Plot each cell state separately. The overlaid symbols and SuSiE inclusion probabilities require additional presentation. |
| [P126, Fig. 2a](https://doi.org/10.1038/s41588-024-01947-9) | Diabetes association results around rs147287548. | Use GRCh38 positions and meta-analysis P values. The chromatin panels are separate. |
| [P186, results and Figs. S4–S5](https://doi.org/10.1016/j.ajhg.2024.10.018) | Female infertility associations. | Keep the additive and recessive model results separate. |
| [P199, Fig. 6A–B](https://doi.org/10.1016/j.ajhg.2025.10.001) | HDL and LDL marginal associations in European and East Asian populations. | Use rs429358 for the LD reference and group-specific r². The two ancestry panels account for two catalog observations. |
| [R010, Fig. 5e](https://doi.org/10.1038/s41588-025-02355-3) | HDL particle size and coronary artery disease near VEGFA. | Use the European-ancestry GWAS results for each trait. Similar peaks alone cannot establish colocalization. |
| [R016, Fig. 3b](https://doi.org/10.1038/s41588-026-02640-9) | Estimated bone mineral density near MEPE and NHERF2. | Preserve missing LD for the MEPE lead. The high-impact annotation requires separate symbols. |
| [R041, Fig. 3](https://doi.org/10.1038/s41586-025-10087-x) | MSR1-region variation associated with C1QTNF5 protein levels, including copy-number and protein-truncating variants. | Split by effect direction. Preserve distinct variant IDs and define a plotting position for each copy-number variant. The native plot draws points. |

## What the public data reproduced

All three panels use GRCh37/hg19. Both direct LocusZoom 1.4 and the Java adapter produced identical marker and gene tables for each panel. The native SVG retained each allele-specific record, including records at the same coordinate. The original graphics objects retained the same counts and scores by position. The largest absolute −log₁₀(P) difference from the input was below 10⁻¹⁵.

| Public summary and chromosome 1 region | Allele records | Lead | Released P |
|---|---:|---|---:|
| [R034 alanine](https://www.ebi.ac.uk/gwas/studies/GCST90301943), 436,210–1,436,210 | 3,593 | rs3121569 | 5.334 × 10⁻¹³ |
| [R040 phosphate](https://humandbs.dbcls.jp/dataset/NHA000203/files.txt), 21,550,000–22,050,000 | 2,229 | rs12144120 | 7.48946 × 10⁻⁹ |
| [R040 alkaline phosphatase](https://humandbs.dbcls.jp/dataset/NHA000203/files.txt), same interval | 2,230 | rs11464937 | 1.01097 × 10⁻¹⁵ |

**R034.** All 276 trait labels and lead coordinates in [Supplementary Fig. 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM4_ESM.pdf) agreed with [Supplementary Table 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx). Each of the 3,591 circles on page 1 matched a distinct source record within 0.01 PDF point per axis. Two additional released records, `1_975133_A_T` and `1_1132938_A_G`, had no matched circle. Both were retained in the replots. The reason remains unknown.

**R040.** Both released Cauchy-combined interaction P values round to the [Supplementary Table 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx) values. The source column is `p_value`. The separate marginal association column would give much smaller P values. Digitizing the [Extended Data Fig. 3a–b](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/PMC12999510.1.pdf#page=17) raster located the lead marks within 328 and 785 bp of their published coordinates, respectively, and within 0.031 on the −log₁₀(P) scale. The phosphate center shifted by half a pixel from an earlier read of the same PDF. Use the summary statistics for numerical comparisons.

**Limits.** Cohort-specific LD was unavailable. No LD colors were reconstructed in the three study runs. The study databases lacked recombination records. A separate ALPL annotation check used hg19 [UCSC refGene](https://api.genome.ucsc.edu/getData/track?genome=hg19;track=refGene;chrom=chr1;start=21750000;end=22000000) and [HapMap rates](https://api.genome.ucsc.edu/getData/track?genome=hg19;track=hapMapRelease24CombinedRecombMap;chrom=chr1;start=21750000;end=22000000). It retained 1,232 associations, 26 transcripts and 291 recombination intervals in the smaller window. A separate TCF7L2 technical control used supplied pairwise LD from public phased donors. Its 334 markers, 25 gene rows and 456 recombination observations agreed between direct and packaged runs, including seven LD rows when supplied.

## Run the native check

Use the full CLI JAR on Java 21 or later and Python 3.10 or later. From the repository root, the [verifier](../../../tools/literature/human_panels/locuszoom_check.py) fetches only the first 2 MiB of the alanine table and first 4 MiB of each compressed interaction file. It verifies SHA-256 checksums, checks that each range reaches beyond the plotted interval, and compares source rows, SVG markers and highlighted leads. Inspect `summary.json` and each `native` subdirectory.

```sh
python tools/literature/human_panels/locuszoom_check.py --jar omicsmatic.jar --download --out study-check
```

For offline checks, replace `--download` with `--sources DIR`. Supply `R034-range.retrieved`, `R040-P.part.gz` and `R040-ALP.part.gz` as exact byte ranges from the [public source manifest](../locuszoom/STUDY-REFERENCES.json). To check the additional annotation panel, append `--tracks refGene.json hapMapRelease24CombinedRecombMap.json` with the two hg19 JSON slices linked above.

For your own region, supply a tab-separated table with `variant`, `chromosome`, `position` and `p` columns. Positions are one-based. Keep allele-specific identifiers distinct. The native plot includes endpoints by default. Choose `--bounds open` to apply the standalone program’s strict interval limits. All three study inputs gave the same membership under both conventions. Use `--p-scale neg-log10` and column `neg_log10_p` for already transformed scores.

```sh
java -jar omicsmatic.jar locuszoom plot --input study-check/panels/R034-Ala/region.tsv \
  --region 1:436210-1436210 --build hg19 --lead 1_936210_A_C --out alanine
```

## Compare with the original software and figures

Use the [original 1.4 release](https://github.com/statgen/locuszoom-standalone/tree/00444379336a8be7a5d885b280eeb2f539d334be) on an isolated Linux installation. Keep its directory structure intact with a configured Rscript, grid and lattice, Python 2.7 with SQLite, and an installation path without spaces. Use trusted local inputs. The study checks used [hg19 refFlat](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refFlat.txt.gz) with SHA-256 `09ae43f2f5c7aba6133b2bf01716e860ab33183a33598aa95aab7a8db3a30282`.

Create a fresh stage containing the three pinned summary ranges. For the optional figure comparison, also supply the two PDFs and two workbooks with their manifest filenames, and install NumPy, Pillow, pypdf and openpyxl for Python 3. The comparison scripts use assertions, so keep Python optimization disabled.

```sh
python3 tools/literature/locuszoom_study_prepare.py "$STAGE" "$STAGE/panels"
python3 tools/literature/locuszoom_study_figure.py "$STAGE"
python3 tools/literature/locuszoom_study_run.py --stage "$STAGE" --jar "$JAR" \
  --executable "$LOCUSZOOM" --python2 "$PYTHON2" --refflat "$REFFLAT"
python3 tools/literature/locuszoom_study_compare.py "$STAGE"
```

The runner constructs regional SQLite databases from the prepared marker tables and refFlat. It runs the original launcher directly, the `locuszoom plot-original` adapter and the native SVG command. Compare the original `locus.pdf` and intermediate tables with the direct release. For pretransformed original inputs the adapter uses `--p-scale neglog10`.

**Warnings and recovery**

- **SKIP3** means an input, the original runtime or a required executable is unavailable. Restore the missing prerequisite. If an online source is unreachable, provide verified ranges through `--sources`.
- **FAIL2** indicates invalid input or a failed comparison. Check assembly, chromosome spelling, marker IDs, P scale, file hashes and the indicated row. Retry in a new output directory.
- Missing in-region P values are omitted with a warning. Missing LD or recombination data limit interpretation of the plot. Review `analysis-status.json`, `WARNINGS.md` when present, and `original.log` for the adapter before using its output.
