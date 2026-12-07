# Shimao demographic graph searches

The Shimao study used the R implementation of ADMIXTOOLS2 to explore admixture graphs for ten populations. Supplementary Figure 8 varies the number of admixture events from zero through eight. Supplementary Figure 9 varies it from zero through three and treats Mbuti, Tianyuan, sEastAsia_EN and Ust-Ishim as unadmixed. The project also refitted the four published Figure 9 topologies to distinguish changes in the genotype panel from changes caused by the stochastic search. The primary article attributes its separate incremental qpGraph analysis to the original C implementation. [Study methods](https://doi.org/10.1038/s41586-025-09799-x) · [Published graphs and scores](https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/41586_2025_9799_MOESM1_ESM.pdf)

## Populations and marker blocks

Table S1 connects the authors’ 207 released genotype records to their excavation groups. The analysis selects the four groups named for graph modelling and adds 26 public AADR v62 reference individuals. The roster is an independent reconstruction of the ten named populations. The paper does not publish the R invocation, individual roster for all reference populations, random seeds or model objects. These choices can affect both the estimated block statistics and the selected topology. [Study data and workbook](../admixtools/SHIMAO.md) · [Reference-panel releases](../admixtools/AADR-REFERENCES.json)

| Graph population | Study or reference group | Individuals |
|---|---|---:|
| Shimao_4k | Shimao_HJGD1 | 24 |
| Shimao_4k_o | Xinhua_o | 1 |
| preShimao_5k | Wuzhuangguoliang | 9 |
| preShimao_5k_o | Wuzhuangguoliang_o1 | 2 |
| Mbuti | Mbuti.DG | 14 |
| Ust-Ishim | UstIshim.DG | 1 |
| Tianyuan | Tianyuan.AG.BY.AA | 1 |
| sEastAsia_EN | Qihe2 and Liangdao2 | 2 |
| YR_MN | China_YR_MN.SG | 7 |
| Yumin | Yumin.AG | 1 |

The preparation script verified ordered marker IDs, chromosomes, base-pair positions and alleles at all 1,233,013 sites. It verified every repacked two-bit genotype against the source coding. The pinned R release retained 558,909 markers, including 483,102 polymorphic sites. The original and packaged genotype commands produced identical 10 × 10 × 711 arrays with the same values, population order and block labels. Parameters include autosomes, `blgsize=0.05`, `maxmiss=0` and the upstream pseudohaploid adjustment. [Panel preparation](../../../tools/literature/admixtools2/shimao_graph_input.py)

## Fixed topologies

The published diagrams appear on physical PDF pages 21 and 23 for Supplementary Figures 8 and 9, with captions on the following pages. The four edge lists transcribe the arrows in Figure 9. Internal node names are assigned here to let readers identify the two parental edges at each admixture event. Published and reconstructed fits use the same drawn connections. Smaller scores indicate a better fit within a given analysis. The last column gives the largest absolute fitted f4 residual Z from the independent R fit. [Transcribed figure topologies](shimao-topologies/) · [Original fit and numerical comparisons](SHIMAO-COMPARISON.json)

| Figure panel | Admixture nodes | Published score | Independent fit | Largest absolute f4 Z |
|---|---:|---:|---:|---:|
| S9a | 0 | 115.20 | 101.44 | 5.03 |
| S9b | 1 | 44.64 | 39.61 | 3.24 |
| S9c | 2 | 31.19 | 25.65 | 2.27 |
| S9d | 3 | 24.10 | 19.79 | 2.18 |

For the single mixture in S9b, the paper shows 88% from one parent and 12% from the other. The independent fit estimates 87.91% and 12.09%. The largest parental-weight discrepancy across S9b–d is 2.59 percentage points, on the S9d N10 → M2 edge (78% published, 80.59% independently fitted). Each direct fit and its packaged counterpart agreed across every returned field, including edge weights, scores, residuals and optimizer results. The study publication does not identify the historical R package version. The validation uses the public v2.0.1 tag, whose package declares version 2.0.0. [Pinned release and comparisons](ORIGINAL.md)

## Automated topology search

The replay sets `stop_gen=100` and preserves the source's additional stopping rule. The last recorded generation can precede 100. It uses Mbuti as the outgroup, one separately seeded search per setting, and the release defaults for candidate generation. Seeds start at 71000 for Figure 8 and 71100 for Figure 9, with the requested number of mixtures added. An initial result exporter failed when it received an R igraph object. The corrected exporter saved the complete candidate objects, and the affected direct runs were repeated from the same seeds. Only complete paired runs enter the table. The historical search sometimes retains candidates with fewer mixtures than the configured maximum. The comparison records their counts, exact-mixture best scores, and any population-bound violations. [Independent source calls](../../../tools/literature/admixtools2/shimao_search.R) · [Comparison code](../../../tools/literature/admixtools2/shimao_compare.R)

| Events | Figure 8 published | Independent free search | Eligible / returned | Figure 9 published | Independent bounded search | Eligible / returned |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 115.20 | 101.44 | 204 / 204 | 115.20 | 149.32 | 113 / 113 |
| 1 | 74.75 | 48.93 | 225 / 225 | 44.64 | 48.93 | 180 / 180 |
| 2 | 44.58 | 26.63 | 323 / 323 | 31.19 | 27.53 | 248 / 248 |
| 3 | 25.06 | 29.69 | 314 / 314 | 24.10 | 24.61 | 296 / 317 |
| 4 | 16.58 | 15.63 | 577 / 577 | — | — | — |
| 5 | 12.36 | 10.45 | 497 / 497 | — | — | — |
| 6 | 11.30 | 8.29 | 502 / 502 | — | — | — |
| 7 | 6.79 | 11.06 | 399 / 399 | — | — | — |
| 8 | 7.72 | 4.66 | 637 / 637 | — | — | — |

Across the 13 settings the R search returned 4,536 candidates. Twenty-one candidates in the three-event bounded search violated at least one population bound. The selected graph has exactly the requested number of admixture events in every setting.

With zero admixture events, all ten leaves necessarily meet the non-admixture bounds. The two independently seeded searches nevertheless returned different tree scores, 101.44 and 149.32. At three events the constrained search returned 24.61, while fitting the figure’s own topology on the same blocks gave 19.79. This shows how starting conditions and the stopping rule can change which topology the search finds.

**Scope of the result.** The CLI checks test the scientific output of the original R software. Differences from the published scores persist with the topology fixed. These data support an independent reanalysis of the released study materials. The authors’ exact historical input panel, software environment and seeds would be needed to resolve the remaining discrepancies.

## Reproduce the study comparison

Use a private working directory for genotype intermediates. Restore OMIX007494, the original Table S1 workbook, and both AADR v62 1240K PLINK triplets (BeyondAncient and Modern). The source receipts include checksums and exact GCS object generations. Install the pinned R runtime and provide the path to its `Rscript` launcher. Python requires NumPy and openpyxl. The script creates its last argument as a new directory and stops on a failed command. [Study workbook restoration](../admixtools/STUDY-REFERENCES.json) · [Published PDF restoration](../kin/STUDY-REFERENCES.json) · [R installation](ORIGINAL.md)

```sh
bash tools/literature/admixtools2/shimao_replay.sh \
    "$OMIX_DIR" "$WORKBOOK" "$AADR_DIR" "$JAR" "$RSCRIPT" "$NEW_WORK_DIR"
```

The final JSON stores each comparison, the fitting seeds, the selected topology, the eligible candidate count and the original published score. If a run returns a missing-input or runtime warning, restore the named dependency before interpreting that analysis. [Execution diagnostics](ADAPTER.md) · [Study comparison](SHIMAO-COMPARISON.json)
