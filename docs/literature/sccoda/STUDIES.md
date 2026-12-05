# Replicate-level composition in P046 and P225

Both papers released the counts needed for a study-specific scCODA fit. P046 supplies replicate annotations and an independently tabulated matrix. P225 supplies donor totals by cell type and a separate diagnosis table. The analyses here use the original 0.1.9 CPU software and the packaged `sccoda` command. Each donor or replicate forms one row of the model. [Verified input sources](STUDY-INPUTS.json) · [Original article anchors](SOURCE-ROLES.json)

## P046 developing cortex

Supplementary Table 7 contains **29,379 cells, 12 replicates and eight cell classes**. Worksheet `Tab7_3` supplies a replicate, condition and cell class per cell. The original `from_scanpy` function and native Java `sccoda aggregate` independently reproduced every one of the 96 counts in worksheet `Tab7_5`, including all eight class labels, after aligning sample and class axes. All 12 condition labels and final library-QC totals in `Tab7_2` also agreed. `Tab7_5` has no zero counts. Its Total column is a check and must be excluded from the model. [Supplementary Tables 1–11, Table 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/41586_2026_10987_MOESM4_ESM.zip) · [Packaged aggregation check](STUDY-AGGREGATION.json)

The authors’ code fits two separate four-versus-four comparisons, `Ctrl` versus `sh4` and `Ctrl` versus `sh7`, using `Condition` as the only predictor. Each of four batches contributed replicates to all conditions, but that code specifies no batch or pairing term. The reference-cell arguments in comments do not enter either model. Automatic selection returned `eN` for the sh4 fit and `IPC-Glia` for sh7. The authors printed the default effect summary and then set target FDR to 0.05. Their Figure 3f labels the oRG increase at FDR below 0.001, and Extended Data Figure 6f labels the other comparison nonsignificant. The archived program does not execute a 0.001 setting. We separately assessed these same fitted posteriors at 0.001. Cell-cycle proportions and the scDist expression analysis are separate outcomes. [Authors’ program, lines 60–78](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/blob/353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig3/scRNA-seq/scCODA.py#L60-L78) · [Article and figures](https://doi.org/10.1038/s41586-026-10987-6)

The published workbook labels the relevant class `RG`. Its proportion ranges from 8.79–14.60% across controls, 8.28–11.07% across sh4 replicates and 31.94–39.23% across sh7 replicates. These observed fractions identify sh7 as the comparison with the increase seen in Figure 3f. The source-level condition names and the figure’s biological labels differ. The count-based comparison supplies the basis for this correspondence. [Published count table](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/41586_2026_10987_MOESM4_ESM.zip)

## P225 dup15q postmortem cortex

Table 3 gives **78,815 nuclei from 20 donors in 17 cell categories**. Table 1 links each donor to a condition. The paper combined RNA counts from 13 snRNA-seq preparations and seven multiome preparations. Each of the 20 donors contributes one model row. Six dup15q donors contributed 23,886 nuclei, seven ASD donors without dup15q contributed 22,358 and seven control donors contributed 32,571. Sixteen sample labels join literally. Four Table 3 identifiers match after removing their documented table-specific `ABN_` prefix. The resulting one-to-one join reproduces all 51 counts by cell type and diagnosis in Table 2, all cell-type totals and all condition totals. Table 2 uses `T-cells` for Table 3’s `T cell`. All 17 categories enter the model, including the distinct `OL` and `Oligodendrocyte` columns. [Published Tables 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339625/) · [Table verification](STUDY-INPUTS.json)

The authors reported no significant differences in cell-type composition. They named scCODA and omitted the version, precise design, reference class and threshold. We fit all 20 donor rows together with control as the baseline and separate ASD and dup15q effects in the same model. The chosen software was 0.1.9, automatic reference selected `Endothelial`, and target FDR was 0.05. The original program replaces 22 zero count entries by 0.5 after reference selection. We used the public counts, without requesting raw controlled human sequencing data. The analysis evaluates the published qualitative endpoint under explicit reconstruction assumptions. [P225 Methods and Results](https://doi.org/10.1016/j.ajhg.2024.07.002)

## Statistical validation

The direct original-program and packaged fits use one CPU worker and 20,000 requested HMC draws, with 5,000 burn-in, ten leapfrog steps and initial step size 0.01. Original 0.1.9 retains 15,000 draws per run. A separate source run used seed 311; the primary direct and packaged runs used seed 117. The original sampler can produce different trajectories across independent invocations at the same seed. Comparisons therefore record numerical differences and effect decisions across chains. A separate check re-evaluates the exact saved packaged posterior with the original `CAResult` methods and compares every reported numeric effect and intercept. Reopening the saved posterior retains all draws and observable labels. [Study comparison](STUDY-COMPARISON.json)

| Reconstructed study model | Credible effects at 5% FDR, original seeds 117 / 311 / final packaged | Published endpoint in final fit | Divergence flags in final fit | Largest rank-normalized R-hat for varying effects across three runs | Smallest bulk ESS for varying effects |
| --- | ---: | --- | ---: | ---: | ---: |
| P046 sh4 versus Ctrl | 1 / 1 / 1 | RG unselected at both 0.05 and 0.001 | 43 / 15,000 | 1.009 | 622 |
| P046 sh7 versus Ctrl | 4 / 5 / 4 | Positive RG effect selected at both thresholds, posterior inclusion 1.00 | 292 / 15,000 | 1.033 | 125 |
| P225 ASD and dup15q versus control | 0 / 0 / 0 | All 34 effects unselected | 7,804 / 15,000 | 1.024 | 249 |

The shared-posterior comparison reproduced all 515 numeric cells in the original effect and intercept tables. Independent chains agreed on all sh4 and P225 decisions. One of eight sh7 decisions changed between the two original seeds; the RG finding held across them. Across the three P225 executions used for between-chain diagnostics, source divergence flags ranged from 5,830 to 7,986. Two earlier packaged executions at the same seed produced 2,523 and 7,623 flags. Every final fit carries the status `requires-convergence-review`. P225’s estimated effects therefore have substantially weaker sampling support than the bare count of zero selected effects suggests. [Per-fit verification and numerical differences](STUDY-COMPARISON.json)

**Sampling warnings.** Inspect the recorded divergence flags, acceptance, between-chain rank-normalized R-hat and effective sample sizes before interpreting estimates. The original package flags an HMC log acceptance ratio below −1,000 and notes that many flags can arise from its spike-and-slab prior. A shared effect call across chains does not resolve poor sampling. P225’s absence of a selected effect leaves differences possible, particularly for rare classes. [Original sampler](https://github.com/theislab/scCODA/blob/v0.1.9/sccoda/model/scCODA_model.py) · [Study diagnostics](STUDY-COMPARISON.json)

## Reproduce from public tables

The input script retrieves the stable original article or supplement, verifies its bytes, and checks every published table margin. The P046 workbook is read without modification. The cloud receipt lists generation-pinned projections of the three composition-relevant source columns and replicate counts; the deposited workbook remains available from the article. The P225 article is already archived at its verified generation. [Sources and restore commands](STUDY-REFERENCES.json) · [Input preparation](../../../tools/literature/sccoda/study_inputs.py)

```sh
python3 -B tools/literature/sccoda/study_inputs.py originals private-inputs input-summary.json
java -jar omicsmatic.jar sccoda aggregate --cells private-inputs/P046-cells.tsv \
  --sample-column Replicate --cell-type-column class --covariate Condition --out new-aggregate
java -jar omicsmatic.jar sccoda fit --counts private-inputs/P046-sh7/counts.tsv \
  --covariates private-inputs/P046-sh7/covariates.tsv --formula Condition --baseline Condition=Ctrl \
  --reference automatic --seed 117 --draws 20000 --burnin 5000 --leapfrog 10 \
  --step-size .01 --fdr .05 --out new-sh7-fit
```

Repeat with `P046-sh4` for the second P046 contrast, and with `P225-all` plus `--baseline Condition=control` for the three-condition P225 model. The original-comparison script uses the installed scCODA Python runtime. Keep the fitted posteriors and per-sample files private. [Original-model runner](../../../tools/literature/sccoda/study_original.py) · [Aggregation check](../../../tools/literature/sccoda/study_aggregate.py) · [Posterior and fixed-summary checks](../../../tools/literature/sccoda/study_compare.py)
