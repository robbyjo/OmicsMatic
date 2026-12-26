# Omics toolbox handover, 26 December 2026 (UTC)

[Audit the P042 germline BRCA table and count HR pathway events](p042-hr-pathway.md) from supplied HRD scores, annotated calls and matched copy-number segments. **CancerVision calling and HRD prediction remain pending.**

[Run Seurat PCA in Java](seurat-groups/pca.md) after scaling or integration. Supply the scaled layer, review omitted features, and send scores.tsv to [native UMAP](umap-native.md). The R053 paper describes this order. Its exact PC selection and UMAP settings remain unknown.

[Check the P054 medaka model](medaka.md) with `medaka --archive FILE --out NEW`. To check an installed model or retrieve the archive, replace `--archive FILE` with `--installed DIR` or `--download true`. Add `--verify-only true` to verify the model without installing it. Releases v1.4.4 and v1.12.1 contain identical `r941_min_sup_g507_model.tar.gz` archives. The authors’ software build and exact model bytes remain unknown. **P054 consensus execution remains skipped.** The study used a modified longread_umi workflow.

[Obtain and verify the P110 Rerio model](rerio.md) with the native `rerio` command. Choose one source with `--archive FILE`, `--download true` or `--installed DIR`. Use `--out NEW` and confirm `--research-use true` only if the model terms permit your internal research use. Add `--verify-only true` to check the model without installing it. The tested scope covers `res_dna_r941_min_modbases-all-context_v001` only. **Licensed Guppy 6.5.7 execution remains skipped.**

[Match measured features between runs](match-between-runs.md) for the matching step reported in P032. Check held-out recovery, incorrect transfers and unverified assignments. Keep licensed MaxQuant execution pending.

[Fit single and joint carrier likelihoods](wilcox.md#fit-carrier-likelihoods) for R052. Use unselected genes for fitting. Check the CHEK2 threshold difference and the MSH6 effect discrepancy before interpreting the selected public panels.

[Refit a carrier burden after omitting each variant](lovo.md) for R009. Compare participant exclusion with fixed-cohort recoding. Verify callability, carrier overlap and each model's sample count.

[Project expression for Seurat label transfer](seurat-transfer.md#project-expression-before-transfer) for P165 and six related studies. Check the expression layer, reference loadings and query depths. Preserve original ranks for comparison with approximate search.

[Check MR-Egger sensitivity to exposure measurement error](egger-simex.md). Compare both I²GX definitions for P125. The published table leaves the SIMEX instrument counts and selection statistic unresolved. Review the audit before interpreting results.

[Integrate prepared SCT residuals](seurat-multi.md#integrate-prepared-sct-residuals) with a fixed reference or a merge tree. P096 uses the first dataset as reference. Verify the gene panel, fit and residual layer. Replay the original ranks for comparisons with approximate searches.

[Choose strict or inclusive PLINK QC filters](plink-native-qc.md#choose-which-side-of-a-cutoff-to-keep) for P243, P176 and R039. Confirm the reference population, panel and stage. Examine the final thresholds again after samples or markers have been removed.

[Compare repeated measurements](repeated-comparisons.md) with the native factorial command for P005, P034 and P048. Confirm matched blocks and correction choices. P034 has 74 available CXCL10 rows and 75 plotted observations. Keep that discrepancy open.

[Run FUSION TWAS and classical COLOC](fusion-coloc.md) for matched tissue models. For P120, P131 and R030, check the full-precision TWAS P value and any unreported posteriors before applying paper-specific criteria.

[Estimate LTPI binary scores in Java](ltpi/binary.md) for P147. Set the target with `--pi` and preserve the seed and sample count. Pass the result prefix to `ltpi quantitative`. Review the configuration spreads before GWAS.

[Build LTPI covariance matrices from LDSC](ltpi/covariance.md) for P147. Review missing pairs, free intercepts, scale and the minimum eigenvalues. The P035 reference panel has an indefinite genetic matrix.

[Compare iBAQ means and sample SDs](ibaq-groups.md) before and after filtering. In P230, inspect KDM1A in the input table. Its missing measurements prevent a filtered comparison. MaxQuant execution remains pending.

[Test differential genotype missingness](plink-missing.md) with PLINK hard calls in Java. R022 and R048 use raw P cutoffs. Supply the correct testing family for P243. The R039 reference uses an absolute rate difference. Check untested markers before writing a filtered panel.

[Measure pixel signal and noise](imc-snr.md) in multiplexed images with optional label masks. For P040 inspect zero backgrounds and undefined cell ratios. Keep the separate mixture analysis for the authors’ cell-level figure. CyTOF acquisition still needs the instrument and its software.

[Rank MAGMA genes for scDRS](magma-rank.md) using existing signed Z scores or one-sided gene probabilities. Review tied cutoffs and the mapping ledger. For P024 the APOE exclusion belongs upstream of MAGMA. P123 reports five gene-set sizes. The original P169 cell scoring still needs the study inputs.

**P234 credible sets.** [Compare original and shuffled SuSiE fits](susie-calibration.md). Figure S3 reports 359 more original sets than the public release. Keep its four-count test separate from the membership summary.

[Audit QTL signals and fit annotation enrichment](qtl-enrichment.md) for P234. Both public archives are sufficient for the 13-tissue audit. A study fit requires aligned VEP 114 annotations, TAD flags and signed log2 aFC. The eight tested fits use synthetic annotations.

[Check TMT precision](tmt-precision.md) before using the P144 permutation selections. Review RANBP6 and MRPL47, plus 15 other unresolved groups. The licensed search remains pending.

[Predict marginal effects and test contrasts](gcta-fixed-contrast.md) with GCTA fixed-effect covariance, a supplied model or Java generalized least squares. For R023, 42 of 45 published panels support only a point check. Review the T2D sensitivity to rounded standard errors.

[Compare gland densities](gland-density.md) using per-gland Welch tests or paired image means. Inspect skipped panels and verify the sampling unit before interpreting the R046 comparisons.

[Fit a UMAT layout](umat.md) from component scores or saved adjacent-stage neighbours. Check the stage order and overlapping graph blocks before use. P104 cites P021 for this method.

[Estimate TWAS inflation](predixcan.md#estimate-model-specific-inflation-for-s-predixcan) from null squared statistics for R024. Choose the paper’s grid or the authors’ separate single-setting job. Check gene matches before supplying a new model to MetaXcan.
[Scan multiple quantitative traits](plink-quantitative.md) with native PLINK models. Choose whether to rank the original trait or adjusted residuals, and specify each predictor set. Check withheld tests before pooled FDR correction.
[Plot model coefficients](jtools.md) with the new native `jtools plot-summs` command. Check the model scale, reference categories and selected terms. The P137 profiles require mean coefficients and standard errors.
[Test weighted group effects](group-effects.md) with `r-stats group-anova` or check published coefficients with `r-stats group-summary`. See the R033 comparison before choosing sample counts.
[Estimate two-dimensional densities](mass-kde2d.md) with native Java. For P051 choose the display or core rule and compare nearest and bilinear assignment. The public measurement check uses different coordinates from the published maps.
[Fit ordered outcomes and longitudinal trajectories](ordered-trajectories.md) for P128. Declare the category order and choose either the reported model or the archived example. Check the prediction settings, warnings and eligibility counts.
[Model nominal outcomes or proportions](study-regression.md) using population-averaged predictions for P128 or the two published beta regression designs for P137. Check complete rows and reference categories.
[Test proportions and calculate statistical power](proportion-power.md) for aggregate counts or specified assumptions. P011 has a published benchmark. P036 and P075 require additional inputs for study replay.
[Calculate distance matrices](parallel-dist.md) for P054 and P156. Check sample orientation and any prior transformations before computing pairwise distances.
[Fit count and right-censored survival models](gamlss.md) for P155. Review the Poisson boundary warning and use the supplied censored times.
[Analyze trait correlations and mediation](psych.md) with `psych kmo`, `psych fa`, `psych polychoric` or `psych mediate`. Check the sample size before using fit statistics. The P131 numerical comparison uses the number of traits. Participant data for P024 and P130 were unavailable.

[Fit repeated measurements](longitudinal.md) with `nlme --input observations.tsv --out NEW`. Include a constant column for a fixed intercept. The three P155 profiles follow the released mouse scripts. Check figure labels, transformed responses and the unavailable iterative bootstrap.

[Fit an empirical null or calculate a methylation smoking score](ewas.md) with `bacon` or `epismoker`. Check the sampler trace and probe coverage. Fixed replay requires supplied bias and inflation. The original P173 script leaves its seed unspecified.

[Adjust traits for pedigree relationships](family-fit.md) with `family-fit --pedigree pedigree.tsv --phenotypes traits.tsv --out NEW`. Compare the published R formula with `--profile methods` for the arithmetic age-squared term. Check the relatedness scale, manual exclusions and sample mapping before using residuals.

[Predict gene expression in Java](predixcan.md) with `predixcan --model weights.db --vcf panel.vcf.gz --mode gt --out NEW`. Confirm allele coding and genome build. Read the warnings and check partial coverage and missing calls before using any predictions.

[Compare exported pathway scores](ipa.md) with `ipa --input PATHWAYS.tsv --out NEW`. Supply BH-adjusted scores as negative base-10 logarithms. Check the missing Z scores, ratio disagreements and unreported contrasts. Original enrichment requires the appropriate licensed software and reference data.

[Audit compound annotations in Java](pubchem.md) with `pubchem --input data.tsv --reference DIR --mass monoisotopic --ppm 5 --out NEW`. Choose a mass definition and tolerance for your data. Review every disagreement and incomplete row. For organism links, use `--taxonomy true` and consult the original sources before drawing conclusions.

[Adjust MAGMA results in Java](magma-adjust.md) with `magma-tools --method adjust --families manifest.tsv --out NEW`. Supply the complete family for BH. Check your declared denominator and review missing tests. Pooling the two P077 worksheet blocks changes 389 significance decisions.

[Run PAM50 subtyping in Java](genefu.md) with `genefu --expression DATA.tsv --model genefu_2.46.0.tar.gz --out NEW`. Review probe coverage and use `subtype` only for rows marked `OK`. The original P042 expression data and processing details are still required to verify the study calls.

[Classify breast tumour profiles with iC10](ic10.md) or review the published P042 calls with `ic10 --published P042.xlsx --out NEW`. Confirm the input modalities, genome build and installed R packages before classification. The published labels alone cannot reproduce the fits.

[Estimate cell density on an existing embedding in Java](scanpy-density.md) with `scanpy-tools embedding-density --h5ad cells.h5ad --basis umap --out NEW`. For P048, recover the exact cells, coordinates, grouping and sample map before attempting replication. Read `groups.tsv` and any warnings before using scaled values.

[Check the layers of a saved LIANA+ fit in Java](causal-fit.md#check-saved-fits-in-java) with `causal-fit layers --fits fitted/fits.tsv --out NEW`. Keep all 100 seeds and the artificial endpoints. A selected signal cycle fails the check. Refit with the original inputs to verify private flows and costs.

[Measure the effect of missing MS/MS links in P144](maxquant-tmt.md#check-the-effect-of-evidence-without-msms-ids) with `maxquant-tmt aggregate --evidence-policy all` and `linked`. Both use the original assignments. Check `group-evidence.tsv` and compare the same proteins before interpreting changed test decisions.

[Compute Popcorn scores in Java](../popcorn-tools.md) with `popcorn-tools --example native` and `popcorn-tools --engine native --request scores.json --out NEW`. Review `SENSITIVITY.tsv` for adjusted cross scores affected by exact zero products. Verify the panels, weighting and source runtime before fitting.

[Test multiple binary traits in Java](regenie-multi-bt.md) with `regenie-tools --method bt-java --phenotype-columns Y1,Y2`. Supply matched LOCO predictions, review per-trait case counts and verify borderline Firth results against the requested upstream version.

[Fit DESeq2 variance-stabilizing trends in Java](deseq2-trend.md) from raw counts with `deseq2-normalize vst --engine native --fit parametric`. Include a group table for a one-factor design. Local smoothing requires the original package or a compatible supplied grid.

[Filter human exome genotypes across shards](bcftools-exome-qc.md) with `bcftools-study --method exome-qc --version 1.10.2`. Choose the paper or release policy explicitly. Verify the withdrawal list and use VCFs containing GT, DP and AD before any GT-only projection.

[Merge human cohort genotypes and summarize calls in Java](bcftools-native-merge.md) with `bcftools-study --method merge --engine native --version 1.9` or `--method summarize --version 1.9`. Confirm the build and use the original engine when non-GT fields are required.

[Look up population allele frequencies in Java](population-frequency.md) with `study-stats population-frequency`. Use `--profile annotate` for local reference VCFs, `--profile r048` for pre-imputation QC and `--profile r037` to audit the original Table.S5 workbook. Keep unresolved and filtered alleles separate from observed zeros.

[Find related commands and their scope](catalog-families.md) with `omics-catalog search --family gcta --out NEW`. Inspect `families.tsv` for 23 related labels used across 54 papers. The catalog preserves the reported tool, evidence and version.

[Import one VCF or ordered chromosome files into PLINK BED in Java](plink-make-bed.md) with `plink-tools --task make-bed`. Review sample selection, allele orientation and discarded phase before QC, PCA or LD. [Call BGEN or VCF dosages for COJO](plink-hard-calls.md) only after checking allele order. For analyses that retain uncertainty, use the dosage workflow.

[Compute dosage LD and clump associations in Java](plink-dosage-ld.md) with `plink-tools --task dosage --engine native`. Use `--operation ld` or `--operation clump` and select `--ld-mode unphased` for correlation or `--ld-mode haplotype` for maximum likelihood on unphased founders. Check sign ties, missingness and member counts before interpreting P107 or adapting P088. For supplied phase use the original engine.

[Score VCF or BGEN dosages in Java](plink-score.md) with `plink-tools --task dosage --operation score --engine native`. Verify the effect allele and missing-call policy for P088, P114 and P150. Inspect both audits before combining chromosomes. The PLINK 2 adapter remains available for original execution.

[Search the revised catalog](catalog-20261226-r2/README.md) with `omics-catalog search --out NEW`. Check `skipped.tsv` first. P054 now lists medaka model supply separately from the modified longread_umi workflow. Pass `--snapshot 20261226` for the previous edition, which qualified the P110 Rerio model operation.

[Cluster weighted graphs in Java](scanpy-leiden.md) with `cell-embed --method leiden --engine java`. Check the objective, resolution and graph definition. A [23-study supplement](scanpy-leiden/paper-uses.tsv) details the human studies, including R043 and R045.

**R038 source update.** The full-text record changed after the 24 December snapshot. The article identifiers and 87 body paragraphs remain consistent in count. Use the [corrected Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) before comparing figure values. The original hash remains in the frozen audit. No Leiden settings come from R038.

[Select Scanpy markers in Java](scanpy-marker-filter.md) with `scanpy-tools wilcoxon --filter-markers scanpy` for detection or `--filter-markers cutoffs` for a fold-change and P-value rule. Check the P column and group-specific results before enrichment.

[Build exact Scanpy neighborhood graphs in Java](scanpy-neighbors.md) with `scanpy-tools neighbors`. Select the intended representation and review cutoff ties. Use `--export-umap true` to pass the graph directly to `cell-embed`. See the [ten study notes](scanpy-neighbors/paper-uses.tsv).

[Fit masked PCA on single-cell expression in Java](scanpy-pca.md) with `scanpy-tools pca`. Keep the full fit separate from the downstream PC selection. See the [11 study settings](scanpy-pca/paper-uses.tsv).

[Fit linear, logistic and Firth dosage models in Java](plink-dosage-native.md) with `plink-tools --task dosage --operation glm --engine native`. Confirm ALT orientation and check the variant ledger for separation.

[Score gene sets and assign cell-cycle phases](scanpy-score.md) with `scanpy-tools score-genes`. Review sampled control genes and sample medians with the [four-paper scoring notes](scanpy-score/paper-uses.tsv).

[Rank single-cell markers in Java](scanpy-wilcoxon.md) with `scanpy-tools wilcoxon`. Use the intended expression layer and check the tie, group size and donor replication warnings.

[Calculate GCTA LD scores from PLINK hard calls](gcta-ld-score.md) with `gcta-tools`. Use the correct population, window and sample-size adjustment. Check regional results for chromosome boundaries.

[Calculate GCTA principal components from a relationship matrix](gcta-pca.md) with `gcta-tools`. Review the sample order, negative eigenvalues and tied components before interpreting the coordinates.

[Compare paired protein abundances in Java](msstats/repeated.md) with `msstats compare-native`. Check subject IDs across conditions. Inspect `competingZero` in `results/models.tsv` before interpreting adjusted P values.

[Compare groups with a numeric DESeq2 Wald contrast](deseq-contrast.md) using `deseq2-tools fit --contrast weights.tsv`. Keep the design order and review any effects reset to zero in `contrast-zeros.tsv`.

[Export a matched LDSC panel](ldsc-reference-panels.md) with `export_panel` set to true in the scoring request. Reuse the same prefix for LD scores and frequencies when fitting overlapping annotations. Check the retained markers, common markers and printed score rows separately.

[Generate LDSC binary annotations](ldsc-make-annot.md) from BED tracks or gene sets with explicit windows. Use the same assembly and one autosome per BIM. Check coverage and coordinates before computing LD scores. The P023 study option includes 517 additional SNPs at interval boundaries across the 22 autosomes.

[Compare standardized S-LDSC effects](ldsc-taustar.md). Use tau-star.tsv for full-fit effects. P092 Figure 6 and its public scripts differ in test direction and the scope of multiple testing. Use ldsc-tools tau-star to see both decisions.

[REMETA quantitative gene tests](remeta-score.md) now pool HTPv4 scores and signed LD across independent cohorts. Verify allele order, missing correlations and family coverage. Use the default HTP precision when comparing with the original merge.

For quantitative REGENIE [variance and joint tests on fixed masks](regenie-five-joint.md), select one exact source bin. Check retained masks when rank decreases. Tied pivots can change SBAT and GENE_P.

[Use fixed five-predictor masks in REGENIE](regenie-five.md) for quantitative and binary burdens. Verify BIM allele order and the intended frequency stratum before testing.

[Build seven gene-test masks](missense-five.md) from five precomputed predictions for P127 and P152. Choose the frequency profile and resolve missing calls before testing.

[Pick one VEP annotation](vep-pick.md) using the ranking rules of nine Ensembl releases. Use `vep-tools --select pick --release 87` for the P136 per-variant rule. This separate selector includes noncoding transcripts by default.

[Prune autosomes and chromosome X for R051](plink-x-pruning.md) with `--chromosome-scope r051` and an explicit assembly. Verify upstream QC and FAM sex codes first. Compare separate and joined PAR windows when needed.

[Fit separate q-values and replication estimates](qvalue-grouped.md) with `qvalue grouped`. Keep complete testing families intact. Inspect failed fits and study-specific fallbacks before using any estimates.

[Pool cohort summaries with GWAMA in Java](gwama-native.md) using `gwama-native`. Choose fixed effects, DerSimonian–Laird random effects, both models or the P074 filters and lead sensitivity analysis. Inspect marker decisions and cohort weights before using results.

[Filter Minimac results and intersect cohorts](minimac3/README.md) using existing VCFs or [prepare an iDEP count matrix](idep/README.md) in Java. Each guide explains when the original runtime is needed, which fields are required and how to act on warnings.

[Run batch METAL analyses and compare cohort exclusions](metal-sensitivity.md) with `metal-native --cohorts`. Use `--exclusions` to omit named cohorts or `--leave-one-out true` to assess each cohort in turn. Check the input roster for shared participants before interpreting changes.

[Analyze multivariate LDSC matrices](ldsc-matrices.md) directly in Java. Use `ldsc-tools correlations` for joint uncertainty and paired differences, `ldsc-tools inference` for P131 and P140-style comparisons and `r-stats factor` for exploratory factors. Supply raw matched S and V for inference.

[Run parallel analysis of genetic traits](genomicsem-parallel.md) with `genomicsem-tools parallel`. Use matched S and V from multivariate LDSC. For the P150 factor calculation add `--fa true --rscript PATH`. Check the source counts, the two retention rules and the limits of the rounded study data.

[Clump GWAS signals across reference populations](plink-panel-ld.md) with `plink-clump --ld-panels`. Use `plink-clump leads --metric preselected` for published index positions. Check missing LD pairs and the limits of the R033 interval comparison before interpreting loci.

[Estimate genetic and sampling covariance](multivariate-ldsc.md) with the native Java command `genomicsem-tools ldsc`. Inspect per-pair SNP sets and jackknife block boundaries before fitting a model. See the guide for the original R singleton-block failure and the three P131 Z score discrepancies.

[Run GCTA COJO in Java](gcta-cojo.md) with `gcta-tools cojo` for stepwise, joint, conditional or reciprocal testing. Check the LD reference, allele alignment and excluded variants. Two original Windows stepwise runs failed during export at P = 0.01. The guide identifies the separate refits.

[Compare two genetic predictors](genetic-conditional.md) with `genomicsem-tools conditional`. Supply full sampling covariance for inference. The R022 residual correlations remain unresolved.

[Fit moderated expression models in Java](limma-fit.md) with `limma-tools fit`. For repeated measurements, use [within-subject correlation](limma-block.md) or specify fixed subject terms in the design. Keep the full feature family. Use `limma-tools decide` to check signed decisions from complete P and effect matrices.

[Fit repeated measurements with missing visits](factorial-mixed.md) using `factorial mixed`. Check blocking IDs and choose between model-based and observed-group comparisons. The P020 source check preserves 12 adjusted P discrepancies.

[Fit count models and compare nested designs](deseq2-fit.md) with `deseq2-tools fit`. Supply dispersions or configure the original DESeq2 package for estimation and optimizer retries. Review missing values and Cook’s exclusions before interpreting results. [Count replacement and refitting](deseq2-fit.md#replace-influential-counts-and-refit-affected-genes) require an explicit threshold such as `--min-replicates-for-replace 7` and estimated dispersions.

[Regress cell metadata and scale expression](seurat-groups/scale.md) with `seurat-groups scale`. Use the cell-cycle scores from `seurat-module cycle` or supply technical covariates. Check rank and cell membership for each split before PCA.

[Integrate multiple LogNormalize datasets in Java](seurat-multi.md) with `seurat-groups integrate-many`. Review the merge tree, joint PCA features and weights. Supply the executed tree and original neighbor ranks to replay Seurat's search.

[Integrate two LogNormalize expression matrices in Java](seurat-integration.md) with `seurat-groups integrate`. Check the anchor feature list and the query weighting space. Supply exported pairs and ranks to retain the original neighbor search.

[Transfer reference labels and numeric features in Java](seurat-transfer.md) with `seurat-groups transfer`. Find scored anchors from shared coordinates or replay an existing search. Review tied scores and missing label weight before accepting predictions.

[Project new observations onto a fixed UMAP](umap-project.md) in Java using feature tables, rectangular distances or ranked reference neighbors. Review ties and disconnected queries before interpreting coordinates.

[Fit stratified LD score regression in Java](ldsc-stratified-panels.md) with `ldsc-tools partitioned`. Combine baseline and target scores, check each trait’s SNP coverage and use the overlap table for overlapping categories.

[Screen pairwise IBD in Java](plink-genome.md) with `plink-tools --task genome`. Choose the PI_HAT cutoff and boundary explicitly. Check unresolved pairs before deciding which samples to keep. Use [KING](plink-king.md) separately for kinship thresholds.

[Estimate univariate LDSC heritability in Java](ldsc-h2-batch.md) with `ldsc-tools h2-batch`. Supply one trait list and a shared LD panel. Each GWAS keeps its own SNP intersection. Review `traits.tsv`, `WARNINGS.md` and the requested scale before interpreting `estimates.tsv`.

[Fit case-control REGENIE predictions in Java](regenie-bt-fit.md) with `regenie-tools --method bt-fit-java`. Declare control and case codes. Verify `folds.tsv` for the 5,000-person cutoff and inspect held-out loss in `cv.tsv`. Pass the fit to `bt-java --model FIT`. Review the Firth differences before using corrected estimates.

[Fit quantitative REGENIE predictions in Java](regenie-qt-fit.md) with `regenie-tools --method qt-fit-java`. Check the cohort in `folds.tsv` and the prediction error in `cv.tsv`. Pass the fitted directory to `regenie-tools --method qt-java --model FIT` with the matching build and trait.

[Run autosomal genotype QC in Java](plink-native-qc.md) with `plink-tools --task qc --engine native`. Choose the order explicitly. For a per-chromosome sample check, add `--maximum-chromosome-sample-missing` and review `chromosome-missingness.tsv` alongside `final-threshold-violations.tsv`.

[Build the STAR second-pass junction list in Java](star-junctions.md) with `star-tools --method junctions`. INTERVAL and MHC Hammer apply different unique-read cutoffs per sample before pooling. Inspect `results.tsv` and use the nonempty four-column `junctions.tab` with the matching reference.

[Pool sorted SAM/BAM files in Java](sam-native-merge.md) with `hts-tools --method sam-merge --engine native`. Inspect `inputs.tsv` before interpreting sample counts. Use `--exact-mapq 60` when the study requires equality. A minimum of 60 also keeps MAPQ 255.

[Fit Harmony in Java](harmony-fit.md) with `cell-embed --method harmony --engine java`. The implementation follows harmonypy 0.0.10. Check the objective and warnings before using corrected PCs. Keep donor and batch as separate columns when that matches the original design.

[Test fitted DESeq2 coefficients in Java](deseq2-wald.md) with `deseq2-tools wald`. Keep the complete family and check `audit.tsv` for missing tests. An effect-size cutoff on selected rows differs from testing a nonzero threshold.

[Embed ranked weighted neighbors in Java](umap-knn.md) with `cell-embed --method umap --engine java --knn joint/neighbors.tsv --knn-mode uwot`. Select the convention explicitly. Review the bandwidths and graph before interpreting the layout.

[Select protein-coding VEP annotations in Java](vep-select.md) with `vep-tools --select`. Choose gene-wide or per-allele transcript fallback explicitly. Review ties, unassigned alleles and unresolved scores before grouping variants.

[Run binary PLINK comparisons with shared cases and controls](plink-contrasts.md) using `plink-tools` with `--contrasts`. Check the overlap report before combining results. Keep dosage reports containing participant IDs private.

[Test multiple quantitative traits in one BED scan](regenie-multi.md) with `regenie-tools --method qt-java`. Supply the fitted trait list or a prediction list and explicit missingness policy. Check the per-trait sample counts and exclusions before using the results.

[Fine-map a locus with SuSiE RSS in Java](susie-rss-fit.md) using `susie-tools rss-fit`. Match signed LD with the summary variants in allele and file order. Review convergence and the retained member mass before interpreting credible sets. The susieR 0.14.2 comparison covers independent examples with simulated phenotypes.

[Score S and G2M expression in Java](seurat-module/cell-cycle.md) with `seurat-module cycle`. Review missing markers and ties. The KP4 comparison uses P134's deposited RNA and independently chosen preprocessing. It does not reproduce the published phase labels or apply P046 regression.

[Classify prepared GraftM 0.14 placements](graftm.md) with `graftm classify`. Supply classified placement JSON and a taxonomy table for assignments and counts. Use `graftm abundance` separately to examine published P054 nitrogen-cycle counts. Neither command searches raw reads, aligns sequences, builds marker packages or runs the placement engine. Full P054 reproduction remains pending.

[Check AutoDock Vina 1.1.2 for P006](vina.md) with `vina p006 --inputs DIR --executable PATH --out NEW`. This independent software check uses one fixed pair, human TULP3 (O75386, v6) and lithocholic acid (CID 9903). The original preparation files and poses were unavailable. Skip this check if the runtime or inputs are missing.

[Generate sparse SAIGE relationship matrices in Java](saige-sparse-grm.md) with `saige-tools --engine native --recipe cohort.json --out NEW`. The default screen can miss relatives. Choose `--pair-screen all` to export the complete threshold graph for unrelated selection.

[Pool binary SAIGE results across ancestries](metal-saige.md) with `metal-native --saige p191`. Check the phenotype case count, second-allele frequency and excluded rows before interpreting the estimates.

[Run single-causal ABF](coloc-signals.md#run-abf-batches-with-java-alone) or [compare multiple SuSiE signals in Java](coloc-susie.md) with `coloc-signals --method susie --engine native` and signed LD. Check incomplete groups before using maximum H4. For R053 use the inclusive `--h4-rule ge` cutoff.

[Compare human splice-site scores with MaxEntScan](maxentscan.md) for P175, P193 and P206. Supply the model files and verify each allele and strand. P175 and P206 used VEP. P206 also required agreement with SpliceAI.

[Measure intron retention with SIRI](siri.md) for P193 using local STAR BAM files and a matched GTF. Check read length, library orientation, splice support and exclusions before using the U-only table for irQTL analysis.

[Map intron retention QTLs](retention-qtl.md) with `study-stats retention-qtl` for P193. Supply one tissue and matching donors. The optional sensitivity analysis uses existing covariates. For public tissue archives, check rejected rows and partial leads before comparing results.

[Screen QTL markers against GWAS associations](ld-screen.md) using the native Java command `vcftools ld-screen`. Check direct overlaps, population and estimator before interpreting an LD threshold. See the Table S2 audit for P193.

[Lift the six eMERGE models](emerge-weights.md) from GRCh37 to GRCh38 for P191. Review excluded sites and indels before using the weights. The verified hypercholesterolemia model uses column 2 for the effect allele.

[Calculate raw scores in Java](aouprs.md) for P191 using one prepared table or all six. Confirm whether missing genotypes were sparse reference calls and review locus coverage before [calibration](prs-calibration.md).

[Check duplicate samples within ADC](adc-duplicates.md) using P130’s visit and missingness rules. Review the two ID transformations before renaming samples. **Never use the 01b output as a PLINK removal list.**

[Review KING matches across cohorts](king-cohorts.md) with the native Java selector or a private KING 2.2.7 installation. For P130 compare the second-ID export with confirmed overlap before excluding records.

[Calibrate six polygenic scores](prs-calibration.md) using the supplied ancestry PCs for P191. The command reads raw score sums, fits a mean and variance for each participant and summarizes observed prevalence by decile.

[Check X and Y calls in Java](plink-sexcheck.md) on a screened genotyping panel. P203 uses Y counts. SPARK combines flagged samples with heterozygosity outliers. Check the original sample roster before applying any exclusions.

[Fit PC-AiR in Java](pcair-native.md) for cohorts with relatives. Use KING estimates or a supplied matrix, check which samples define the axes and review projection coverage.

[Fit genetic principal components in Java](plink-genetic-pca.md) with separate frequency and fitting samples. Check the weights and projection policy. For P191, [fit approximate PCs with an explicit seed](plink-approx-pca.md) and check the residuals.

[Draw stacked bars and total counts](ggplot2/BARS.md) in Java. P073 Figure 3a and its workbook give different totals. Choose the source explicitly.

[Native GTF import and gene annotation](gtf-import.md) checks P032's exact gene ID join against GENCODE v41. Keep gene identifiers separate even when names coincide.

[Apply imputed-panel QC to REGENIE](regenie-qc.md) for R038, R040 or P250. Check the sample roster, marker IDs and the source of each INFO score.

[Test dominant and recessive inheritance](regenie-nonadditive.md) with REGENIE step-2 predictions. Check ALLELE1, expected homozygote counts and sparse Firth diagnostics.

[Test imputed BGEN probabilities](regenie-bgen.md) with matched REGENIE predictions. Check allele order, Oxford sample IDs and INFO. Review the 2.2.4 sex assignment warning before comparing historical results.

[Run single-variant tests on chromosome X](regenie-x.md) with REGENIE predictions for quantitative or binary traits. Check FAM sex, genome build, dosage compensation and chromosome 23 predictions before interpreting the results.

[Fit conditional cell-type regressions](ldsc-seg.md) for prepared LD scores as in P150 and P162. Check SNP order, shared baseline annotations and each control set before interpreting the positive-tail tests.

[Draw ranked enrichment curves and extract sample labels](gseaplot.md) with the new native commands. For P032 a full ranking and the complete gene set are required. S18 supplies the scores only.

[Run pathfindR network enrichment](pathfindr.md) with scored subnetworks or the original 1.6.4 search JAR. For P032 the archived condition filter returns zero rows. Use full condition labels only for a documented sensitivity analysis.

[Seurat feature selection](seurat-groups/features.md) now supports single-layer VST and integration rankings. Inspect near ties before using the native selection. Supply Rscript to match the reference trend. P096 uses supplied ranks after SCTransform.

[Check reported percentages and P values](frequency-audit.md) with Java. Keep the R006 FLT3 comparator count unresolved and confirm the Figure 1c INFL3 label.

[Native DESeq2 sample PCA](deseq2-pca.md) accepts VST, rlog or adjusted matrices. P032 uses two metadata fields for color. The public RNA check is separate from its peak analysis.

[Native DESeq2 regularized log](deseq2-rlog.md) covers a transformation used in P013, P046, P049 and P220. Review the P046 count and donor assumptions before interpretation.

[Native limma batch adjustment](limma-batch.md) covers the P046, P168 and P201 methods. Review the P046 donor and cell-type confounding before interpreting the combined fit.

[Search the current 250 papers](catalog-20261226-r2/README.md) or open the [tool uses](catalog-20261226-r2/tool-uses.tsv) and [implementation status](catalog-20261226-r2/implementation-status.tsv). This edition includes 63 Nature, 102 Nature Genetics and 85 AJHG articles. It records 4,409 uses across 3,983 paper–tool pairs and 1,066 labels. Of those labels, 955 have tested operations, including 549 native Java subsets and 406 upstream adapters. These tested operations cover 4,100 uses across 3,699 paper–tool pairs.

**[Review skipped analyses](#skipped-analyses-for-26-december-2026).** The 18 skipped labels affect 62 uses across 51 papers. Nine tools are missing, six need review and three are excluded. Check the next steps in `skipped.tsv` from `omics-catalog search`. Use your own eligible licensed runtimes for LoupeR, CIBERSORTx and Gurobi. Leave MaxQuant and MaxDIA execution pending. Cell Ranger stays excluded.

[Apply DESeq2 variance stabilization in Java](deseq2-vst.md) with a supplied trend or estimate the trend in R. Review the P086 function correction and the EPICC study comparison.

[Filter genes and combine technical replicates](edger-filter.md) in Java. Choose edgeR filtering or a study threshold for P104, P182, P183, P212 or P237. Review the input groups and library sizes first.

[Add pooled METAL frequencies to APEX signals](apex/FREQUENCIES.md) for P212. Choose gene-specific or shared markers and check the reported allele before using a frequency.

[Calculate a GWAS effect difference within each cohort](metal-contrast.md) for P107, then combine the differences with inverse-variance weights. Check the effect allele and unmatched strata before interpreting the pooled result.

[Compare sample networks and plot distances](snf.md) for P195. The public boundary scores support one layer. Fusion requires additional matched inputs.

[Compare paired genotypes](bcftools-concordance.md) with BCFtools and HTSlib 1.9. Review shared records, the sample roster and SNP and indel discordance. Keep verbose reports private.

[Sort and index lifted array VCFs](array-sort.md) with Java. Use the mapped directory, inspect the target contigs per file and review the original assembly warnings before checking concordance.

[Compare HDAC3 protein measurements](ibaq-sensitivity.md) with pooled and Welch tests. Check which decisions depend on missing-value imputation. The licensed MaxQuant search remains skipped.

[Convert UK Biobank array VCFs to GRCh38](array-liftover.md) with the historical CrossMap 0.2.7 rules. Review changed reference alleles, strand and rejected markers before calculating concordance.

[Check all four LIANA+ objective terms](causal-fit.md) in R046. Rerun older fits for the per-seed checks in `objective-checks.tsv`. Supply your own eligible Gurobi license or explicitly choose the independent SciPy analysis.

[Compare brain QTLs with GWAS signals](brain-coloc.md) per probe. For P183, review the quantitative sample-size rule and distinguish gene counts from trait-specific loci.

[Select and refit regional GWAS leads](joint-leads.md) with SuSiE and joint regression. R010 publishes refitted coefficients. Keep the initial decisions separate.

Review [seven Genomic SEM uses](genetic-parallel/study-uses.md). [Run genetic parallel analysis](genetic-parallel.md) before choosing a model. P150 used factor eigenvalues. Supply both standardized LDSC matrices and review the crossing rules.

[Test enrichment and effect direction](binomial-enrichment.md) with exact binomial probabilities. Review the P144 correction mismatch and the P126 concordance denominator.

[Trace two-stage MR and colocalization](mr-replication.md) for R053. Check how broad replication groups map to fine cell types and review the published count discrepancy.

[Compare germline genotype counts and ranked signature groups](genotype-comparison.md) for P042. Report carrier and allele frequencies separately.

[Review deCODE and Sanger QC](cohort-qc.md) for R047. Check the center before applying the 95% proper pairing threshold.

[Compute sample NRD from bcftools reports](sevenbridges-nrd.md) for R047. Review informative SNP counts before accepting identity. Hosted execution remains pending.

[Filter by founder frequency before LD pruning](plink-maf-prune.md) for R047, R009 and P116. Separate strict cutoffs from PLINK’s inclusive filter.

[Compare recurrent genes across cohorts](aml-comparison.md) with two-sided Fisher tests. R006 Table 1 uses 323 comparators and Figure 1c labels 762.

[Count recurrent genes by patient](aml-recurrence.md) and audit R006 Tables 1 and 3. Confirm the FLT3 denominator and the two frequency-only participants.

[Calculate MATH scores](math-score.md) from selected human tumour allele fractions or group supplied scores. Check the conflicting P042 group sizes before interpretation.

[Review Flagger reliability across human assembly intervals](flagger/REGIONS.md) and reconcile published row totals with unique physical coverage.

[Compare protein abundance in Java](msstats/artms-native.md) from MaxQuant evidence and review missing or unconverged fits before interpreting the results.

[Compare four copy-number models](panel-models/CNV.md) for binary and quantitative traits, or reproduce the 117 published trait selections from the AJHG workbook.

[Select gene–environment interactions](logistf/SELECTION.md) for binary or quantitative outcomes and inspect all 100 published R040 discovery sets.

[Convert PLINK arrays to VCF](plink-vcf.md) with separate BED/BIM/FAM paths, UK Biobank marker QC and chromosome-specific output. Check reference orientation and ploidy before use.

[Prepare ancestry-weighted LD](meta-ld.md) with explicit effective sizes for SuSiE. Verify the reference groups and inspect marker exclusions and the P200 Z-score comparison before fitting.

[Run two-stage LD clumping](gwas-groups.md) for P200. Review the definition of previously occupied regions and the reference sample count.

[Select and group lead associations](plink-leads.md) with explicit distance and LD thresholds. Check whether the study merges points or interval endpoints. Review reported differences in P035 and P097.

[Fit quantitative protein or metabolite associations](plink-quantitative.md). For P097, check age and sex effects, prepare phenotypes before screening variants and inspect each conditioning round. Use explicit plotting positions for residual ranks.

[Run additive PLINK models in Java](plink-strata.md). For P224, compare the base and BMI-adjusted panels in each sex stratum. Check the BIM A1 allele, missing genotypes and the actual fit used for each binary test.

[Test binary gene burdens with Firth correction](regenie-bt-burden.md). Review the P090 site and mask thresholds, the P154 correction setting and the R044 recessive example. Check the number of cases, controls and failed tests before using adjusted results.

[Combine quantitative burden scores with SBAT and GENE_P](regenie-sbat.md). Start with the P207 example. Compare the number of scored masks with the SBAT rank and check which components entered GENE_P.

[Run quantitative SKAT, SKAT-O and ACAT-V](regenie-vc.md) with existing LOCO predictions. Inspect the alternate allele cutoff, ultra-rare collapse and rho diagnostics for each gene.

[Test quantitative gene burdens with REGENIE predictions](regenie-burden.md) in Java. Use matched LOCO predictions, check the counted allele and review singleton carry in the membership report.

[Test case-control associations with REGENIE predictions](regenie-bt.md) in Java. Choose the score test or a Firth correction and verify the original cohort settings.

[Compare metabolic and GWAS credible sets](metabolic-clpp.md) with Open Targets 25.09. Review the GP6 discrepancy before using the lactate results.

[Compare SuSiE credible sets](susie-resolution.md) by lead frequency, member count, genomic span and PIP quantiles. Reproduce R038 Extended Data Figure 6 and check missing loci.

[Compare polygenic score models](prs-comparison.md) on matched traits. Reproduce the six-model Taiwan Precision Medicine Initiative comparison from Tables S9–S14.

[Build a weighted nearest neighbor graph](seurat-groups/wnn.md) from paired cell embeddings. Choose the components for P032, P082 or P187 and check which search produced the ranks.

[Compare GWAS estimates and PRS performance](ldsc-concordance.md) for R037, R038 and R051. Check the exact trait IDs, the measurement scales and the eight FinnGen ratio discrepancies.

[Test and screen LDSC estimates](ldsc-inference.md) for P131, P140, R040 and P203. Check family completeness, dependence, reported precision and the availability of independent replicates.

[Calibrate GWAS by cohort with LDSC](ldsc-calibration.md). Fit or supply each intercept, choose how to handle values below one and check the applied effect scale before pooling.

[Screen SMR and HEIDI results for eight studies](smr-screen.md) using original tables or prepared summaries. Review missing evidence, correction families and the conflicting BMI threshold.

[Select GWAS variants before and after METAL pooling](metal-eligibility.md) or audit published summaries. Check the study thresholds, skipped rows and sample denominators.

[Count copy number events by gene](plink-cnv.md) with prepared human calls and a FAM file. Compare the P114 case and control event totals with distinct carriers before interpreting recurrence.

[Run dominant and recessive Fisher tests](plink-fisher.md) on hard calls or check the selected P097 protein missingness tables. Review allele order and unadjusted minima before interpreting window leads.

[Map paired structural variants in Java](delly/PAIRED-TILES.md). Check directional recurrence, distinct tumors and exclusions at exact region ends. Unreported cells remain unknown.

[Transform RNA counts and adjust expression with native voom](voom-native.md). Export log CPM, precision weights and feature-specific weighted residuals. Review which covariates to keep.

[Run quantitative fastGWA](fastgwa-quantitative.md). Select mixed or linear regression and check the fitted model, allele frequencies and omitted variants. A mixed-model request fails if GCTA silently switches to linear regression.

[Test LDSC annotations in Java](ldsc-annotations.md). Choose the coefficient or enrichment test, define complete comparison groups and check adjusted probabilities. Includes a discrepancy in the published thyroid results.

[Estimate matched SNP enrichment in Java](ldsc-matched.md). Compare annotation heritability with MAF- and TSS-matched controls. Inspect each fit, control selection and paired block deletion before reporting a fold.

[Test quantitative traits with REGENIE predictions in Java](regenie-qt.md). Use matched step-1 predictions, verify the counted allele and check sample exclusions. The guide includes five upstream versions and four test cases per release.

[Fit two-component marker mixtures in Java](marker-mixture.md). Compare the P040 assignments with mclust, review posterior probabilities and check noise means before interpreting ratios.

[Compare P144 Figure 3r with exported TMT measurements](tmt-figure.md). Review the BCAT2 discrepancy and the unnamed point. The MaxQuant search remains pending.

[Recalculate Bakta RNA counts](bakta-counts.md) and compare P054 quality labels. The Java operation covers final report totals. Skip annotation.

[Run HotMAPS spatial clustering](intogen/HOTMAPS.md) for P042 using the v2023 source. Check the omitted group, mapping coverage and native correction before fitting.

[Prepare and filter MutPanning results](intogen/MUTPANNING.md) for P042. Verify alignment evidence and review rescues before combining driver calls.

[Calculate CBaSE positive selection](intogen/CBASE.md) for P042 with the v2023 script. Prepare the mutation table in Java and verify the model, retained simulations and warnings before fitting.

[Test mutation clustering in Java](intogen/ONCODRIVECLUSTL.md) for P042 using the matched coding intervals, cohort substitutions and genomic signature. Review eligibility before using the analytical probabilities in the consensus.

[Calculate OncodriveFML in Java](intogen/ONCODRIVEFML.md) for P042 with cohort mutations, element definitions, impact scores and triplet weights. Review score coverage, simulation depth and sample eligibility before fitting the consensus.

[Test regional mutation enrichment in Java](intogen/SMREGIONS.md) with the SMRegions calculation for P042. Keep the simulated background, selection thresholds and random seed with the results. The study configuration remains uncertain.

[Review dNdScv estimates in Java](intogen/ROLES.md). Check P042 driver roles and manual review, and compare the P111 group selection rules.

[Run sex-stratified GWAMA tests in Java](gwama-sex.md). Pool independent estimates and check the R035 and P074 decision rules and limitations.

[Fit exploratory factors in Java](factor-gwas.md). Check trait correlations, sampling adequacy, factor axes and the P150 and P035 input limitations.

[Screen kinship and select samples in Java](plink-king.md). Use exact KING cutoffs, compare cohorts and review the selection steps for R048, P123, R022 and R051.

[Run native limma mean-rank gene-set tests](limma-gene-sets.md). Compare the R015 cell-type results and review the differences between Methods and Supplementary Figure 22.

[Check sample heterozygosity with native PLINK calculations](plink-het.md). Compare observed rates and inbreeding coefficients, then review pooled or group-specific outliers for P175, P176 and P191.

[Select PEER factors by eQTL discovery](peer-selection.md). Compare study-specific rules, test complete association families or run a native linear scan. Check ties and unresolved choices before reuse.

[Estimate mitochondrial heteroplasmy and test expression associations](mgatk.md) for P144. Select the article Methods or a script profile before comparing gene ranks.

[Count copy-number events and affected patients](cna-burden.md) from R006, event ledgers or GATK segments. Resolve the conflicting R006 group totals before interpreting comparisons.

[Compute MTAG maximum FDR and equivalent sample size in Java](mtag-fdr.md) from aligned Z statistics, variant sample sizes and ordered covariances. Preserve the original per-variant N.

[Evaluate dilated cardiomyopathy polygenic scores](prs-dcm.md) with the native Java workflow for P088. Check the conflicting Amsterdam score labels before interpreting the published estimates.

[Compute PLINK 2 score sums and evaluate binary outcomes](plink-score2.md) using native Java. The R048 workflow checks phenotype alignment and distinguishes repeated weights from duplicated genotype IDs.

[Compute polygenic scores with PLINK 1.9 conventions](plink-profile.md) from BED hard calls in Java. Check sample coverage and excluded weights for each model. The R048 and R049 comparisons use synthetic genotypes.

[Compare LDSC heritability with independent lead counts](ldsc-leads.md) using native Java. The R042 figure and Table S3 differ for 199 of 249 traits. Choose the source and interval explicitly before comparing results.

[Prepare an iTALK reference](italk.md) and audit the 728 P167 interaction columns. The panel check adds RAMP2 to the symbol list only. Use the separate expression commands to rank genes and find matches by class.

[Classify human intervals with RefSeq](refgene.md) for region labels, flanking genes and the P208 coding or splice screen. Check the R037, P088 and P208 differences before comparing study results. An exonic label alone does not establish a protein change.

[Analyze supplied REVEL scores](revel.md) for P103 severity and all-case ranking or test the protein-altering score rule in P194 and P220. Check unresolved scores before interpreting a result. The diagnosed-only benchmark and complete burden masks remain unverified.

[Build an interactive Gene Ontology network](term-network.md) from ranked terms and shared genes with `term-network`. P098 yields 72 terms and 351 links. Read the figure discrepancy before using these counts.

[Compare supplied missense predictions in Java](missense-votes.md) with `missense-votes coast` for P204 and `missense-votes tally` for P222. Check unclassified transcripts, missing votes and the chosen score cutoffs. The commands use precomputed calls only.

[Compare signals with dated GWAS Catalog associations](catalog-match.md) using `catalog-match`. R037 uses mapped phenotypes, R041 screens CNV intervals with ancestry and LD evidence, and R040 uses curated interaction tests. Review incomplete LD, unmapped traits and exclusions before interpreting a negative search.

[Call cells from a raw matrix with STARsolo EmptyDrops_CR](starsolo-emptydrops.md) in Java. Use full mode for all nonempty barcodes. Standalone compatibility omits the last nonempty column as the original loader does. Check WARNINGS.md for rank-only results.

[Summarize peptide intensities in Java](msstats/native-summary.md) and pass the protein table directly to `msstats compare-native`. Confirm a single fraction and light label before running. Review imputation counts and missing runs. The MSstats spike-in check covers three normalization methods and 270 comparisons. The original P032 pulldown measurements remain unavailable.

[Prune correlated variants in Java](plink-native-pruning.md) with PLINK 2 hard-call rules, founder and marker masks, and both scan orders. Check the reported window and step before applying P244, R009 or R044 settings.

[Prioritize GWAS signals across traits for PLINK clumping](plink-gleanr.md) with the P244 GLEANR filters, study counts and GRCh37 panel. Review tied leads and ambiguous rsID mappings. Exact study reconstruction requires the original inputs.

[Adjust GWAS sample overlap for GLEANR](ldsc-gleanr.md) using fitted LDSC intercepts, their uncertainties and sample SDs. Check the full screening family before selecting traits. The original 137-trait inputs remain unavailable.

[Run native Spearman t-SNE](tsne-spearman.md) with a supplied panel or MAD selection. The R006 public control checks both distance formulas. Exact reproduction needs the corrected matrix and study panel.

[Review tumor and normal allele counts](gatk-hets.md) with native GATK site selection. Fitted runs also check the original site exports. Review depth and sample pairing before interpreting allele balance.

[Select multi-ancestry GWAS leads](ukb-novelty.md) and search for prior associations by trait and descendant terms. Check reference coverage before interpreting unmatched leads.

[Assign R047 rare-variant carriers](ukb-carriers.md) for 31 coding and untranslated-region models. Generate ancestry-specific counts or adjusted effects for pooling. Verify the Table S22 caution list separately.

[Analyze copy-number timing and focal amplification](cna-timing.md) from existing P042 tables or Sequenza calls. Review differences between the script and Methods before interpreting results. CancerVision execution remains skipped.

[Run PheWAS models](phewas-association.md) with scores, genotypes and explicitly coded outcomes. Check the published P235 precision limits before comparing results. [Run shaPRS](shaprs.md) for two-study effects and signed LD. Check overlap and fallback rows before downstream scoring. [Use r2redux](r2redux.md) to estimate accuracy intervals and compare two scores. Check whether the analysis requires signed correlations or squared correlations.

[Check protein-group FDR](protein-group-fdr.md) on existing score tables. Compare reported ratios within ties and send the selected rows to TMT quantification. Licensed MaxQuant execution remains pending.

[Open an existing MCD v2 file](mcd.md) to list regions, export a float32 OME-TIFF or prepare the training crop in Java. P040 CyTOF 7.1 instrument acquisition remains unverified.

[Run RapidoPGS-single for R048](rapidopgs.md) to fit quantitative and case-control weights. Check LD block coverage before scoring. Only 15 of 100,000 example variants matched the bundled hg38 map.

[Combine individual scores with SMTpred](smtpred.md) for R048. Verify the paired log estimates and the target trait before scoring. Use the known-correlation fallback only for simulations.

[Check R049 with poolr](poolr.md). The reported 18-test cutoff identifies all six annotated study-wide associations. The 38-trait matrix and estimator remain unresolved. Read the separate Table S12 correction warning before interpreting score associations.

[Fit the R049 twin models](openmx.md) with Java or OpenMx. The audit covers 159 printed estimates. Check the rank convention and complete pairs before interpreting results. The original participant records require separate access.

[Check R050 quantile trends](scoretrend.md) with the full sampling covariance. Recheck the scaling choice before interpreting ratio intervals. Table 2 lists 18 traits with at least two flagged quantiles at λ = 1.2, compared with 15 in the text.

[Run R051 prior comparisons](loo.md) with CmdStan or replay posterior draws. Review chain convergence, high Pareto k values and the paired standard errors before drawing conclusions.

[Partition chromosome X in Java](lavapart.md) for R051. Review the external PAR2 endpoints and the difference between the complete and MHC-excluded block counts before using the ratios.

[Use qqman](qqman.md) for GWAS Manhattan and Q–Q plots. Check the R049 example against the complete arachidonic acid scan, Table 3 and Table S5.

[Fit GENESIS M2](genesism2.md) for GWAS effect sizes, polygenicity and SNP heritability. For R051, replace the assumed height totals with the actual regional sample counts before claiming replication.

[Compare XCI scenarios with LineModels](linemodels.md). Table S9 has 35 UKB and three FinnGen entries per region. The methods give a different count. Check the omission analysis and the fitted probabilities before interpreting a group.

[Compare the seven R052 cancer studies](wilcox.md). The Catalog matches all 21 Table 2 counts. Check eight selection differences in the supplement and review the melanoma DCX value before interpretation. The R comparison uses a compatible dplyr version.

[Review GC-FID trace integration for R049](chemstation.md). Check reported denominators, overlapping peaks and class assignments before profiling. The paired instrument files are public validation examples. The original participant chromatograms are unavailable.

**Pending work.** Filter with `--status missing` for 9 labels or `--status needs-project-review` for 6 more. For R053 [check DeepPheWAS counts and exclusions](deepphewas.md). Skip cohort replication without authorized records and matching definitions. Skip ZEN image acquisition without eligible hardware and software. Read `WARNINGS.md` and the instructions in `tools.tsv` before using any results. For R052, preserve the original keys when comparing the supplement and Catalog. Skip LoupeR export until you supply your own licensed converter and eligible 10x inputs. Export validation is pending.

## Skipped analyses for 26 December 2026

**Skip these 18 labels when running the 26 December edition.** The [status table](catalog-20261226-r2/implementation-status.tsv) and [study records](catalog-20261226-r2/tool-uses.tsv) identify 62 uses in 51 papers. This leaves 15 open items after the three exclusions. Match study IDs to the [paper list](catalog-20261226-r2/papers.tsv). Keep private credentials and licensed software outside Git.

Use the [catalog search](catalog-20261226-r2/README.md) to narrow the list to a particular study. Check `skipped.tsv` even when the search succeeds. A supported command for an exported file covers only the operation in its guide. Keep the original acquisition, search or hosted analysis marked as skipped until it has been independently verified.

**Read the next step for each skipped tool.** In a new output directory, run
`java -jar omicsmatic.jar omics-catalog search --paper P054 --out review`.
For up to five skipped labels the console and `WARNINGS.md` show each reason and action.
For larger searches use the `next_step` column in `skipped.tsv`. The same advice appears in
`tools.tsv`. The four pending study reviews below apply only to a single matching observation with
the reviewed paper ID, PMC ID, version field and status. A missing version stays blank.
Catalog searches do not run the underlying analyses.

**Source review updated 26 December 2026.** The [five historical attributions from four papers](pending-source-review.json) still undergo source checks. Four remain on the pending list. [P054](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Par54) identifies the medaka model but leaves the software release unspecified. The [longread_umi public release](https://github.com/SorenKarst/longread_umi/releases/tag/v0.3.2) establishes the base version only.

From the repository root, run `python tools/literature/check_pending_evidence.py` to list all 15 outstanding actions as TSV. Add `--fetch` to check the four public article snapshots against their recorded SHA-256 digests, DOIs and paragraph anchors in memory. Paragraph hashes cover the UTF-8 text of each XML paragraph with inline nodes joined in document order and outer whitespace removed. The [checker](../../tools/literature/check_pending_evidence.py) performs no study analysis. An unavailable input returns SKIP3. A mismatch returns FAIL2 and withholds the list.

### Missing implementations

| Tool | Papers | Action |
| --- | --- | --- |
| MaxQuant | P014, P032, P144, P230 | Leave licensed searches pending. For existing files see [protein groups](protein-group-fdr.md), [P144 reporter signals](maxquant-tmt.md) and [P230 iBAQ](reporter-quant.md). A new search requires an eligible installation and the original study settings. |
| MaxDIA | P014 | Leave the licensed module pending. Confirm the MaxQuant module version and settings before comparing searches. Use the [P014 export audit](maxquant-workflows.md) for released results. |
| LoupeR | P087 | Users supply their own eligible LoupeR 1.1.4 converter and 10x data. Keep conversion pending. [Prepare RNA data and labels](louper-export.md) offline. |
| Gurobi | R046 | Supply your own licensed installation and private license configuration. Keep Gurobi pending until the original solver is verified. [LIANA+ checks](causal-fit.md) identify the separate SciPy results. |
| CancerVision | P042 | Obtain the study's execution configuration and authorized comparison data before claiming pipeline agreement. Review existing calls with [copy-number timing](cna-timing.md) or [MATH](math-score.md) where applicable. |
| CyTOF software | P040 | Acquisition requires the original instrument and software. Use the [MCD guide](mcd.md) only for existing image files. |
| ZEN | R053 | Image acquisition requires compatible microscopy equipment and licensed software. Seek the authors' measurement definitions and validation images. The [MR results](mr-replication.md) cover a separate analysis. |
| DeepSTARR | P138 | [Study-specific adaptation of the DeepSTARR architecture](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553301/#Par24). Skip the analysis. Require independent evidence for the study’s adapted model before treating a public implementation as equivalent. |
| ICE Analysis | P011 | [EditCo ICE CRISPR Analysis v3.0](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645644/#Par35). Skip execution. Check a matching study report and the reported software version before comparing results. |

### Operations awaiting review

| Tool | Papers | Action |
| --- | --- | --- |
| Churchill | R006 | Obtain the original configuration and authorized reference calls before comparing the workflow. [Recurrence](aml-recurrence.md) and [matched-site checks](gatk-hets.md) cover downstream summaries. |
| Velsera Seven Bridges | R047 | Hosted execution requires a permitted deployment, app revisions, data access and approval of charges. Use [task file checks](sevenbridges-outputs.md) for full task exports and [offline concordance checks](sevenbridges-nrd.md) for existing reports. |
| Seven Bridges RHEO | R047 | Confirm the account, authorized automation package and costs before any live run. Use [local checks](sevenbridges-rheo.md) and [review exported run details](sevenbridges-rheo/report.md) before using any results. |
| NIS-Elements Basic Research | R046 | Verify instrument access and software eligibility with the imaging facility. Offline summaries cannot verify microscope acquisition. |
| AlphaFold 3 | R042 | [AlphaFold 3 via AlphaFold Server](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/#Par39). Keep execution pending. Require authorized study-specific evaluation. A database lookup cannot validate the server results. |
| longread_umi | P054 | [Study-modified longread_umi v0.3.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Par54). Keep the analysis pending. Establish the exact study revision and its provenance. A public base release alone cannot verify the changes. |

### Excluded by request

| Tool | Papers | Action |
| --- | --- | --- |
| Cell Ranger | 40 | Skip installation and execution. |
| Cell Ranger ARC | 2 | Skip installation and execution. |
| Cell Ranger ATAC | 2 | Skip installation and execution. |

## Earlier work through 20 December

The remaining notes describe the previous catalog. Use `--snapshot 20261220` to reproduce its counts.

**Protein groups with zero intensity.** [Read P014 or a proteinGroups.txt export](protein-groups-audit.md) to compare peptide support, coverage and intensity by sample. Keep the seven P014 zeros with peptide support and review the 14 total differences. Licensed searches remain skipped.

**More than two categories?** [Run an exact Fisher test](fisher-tables.md) with every observed cell, including zeros. R006 Table 8 uses different observed group sizes for the two tests.

[Extract a PLINK BED subset](plink-subset.md) with `plink-tools --task subset`. Feed in a pruning list, paired FID and IID selections or declared chromosome ranges. Read the unmatched IDs before using the panel.

[Run Pearson or Spearman tests](r-correlation.md) on paired measurements or screen a matrix against one column with `r-stats cor`. Use `--exact false` for P087's ordinal fibrosis comparison. Check group sizes, omitted pairs and the reported inference method.

[Calculate detection-weighted colocalization fractions](coloc-mspa.md) with `coloc-signals mspa`. For P097 check the peptide denominator in Tables 8 and 10 separately from the Tarkin and QMDiab replication calls in Table 2.

**Only PP3 and PP4 available?** [Review reported colocalization probabilities](coloc-reported.md) without filling in missing hypotheses. R035 uses separate decisions for plasma proteins and primary tissues. Check allele order before interpreting effect directions.

**P235 block lengths.** [Call or review PLINK 1.9 blocks](plink-blocks.md) and compare regional maxima. All 15 regional runs matched direct PLINK. The paper’s autosome-wide percentiles remain unresolved.

**Check which error rate you need.** [P032 spectrum-level q-values](human-psm-qvalue.md) concern existing interact reports only. Keep them separate from the SAINTexpress interaction BFDR and the paper’s original MaxQuant search.

**Check the iBAQ charge setting and zero counts.** The [Java measurement workflow](ibaq/evidence.md) reads paired settings, checks raw-file assignments and preserves undefined values. Five human exports supplied 51,635 numeric comparisons. P230 still lacks original linked features.

**Check MaxQuant settings and sample assignments before combining intensities.** [Native design and export checks](maxquant-workflows.md) cover the P144 deposit and independent DDA and MaxDIA controls. Licensed search validation is pending.

**Check the shared prior in P201.** [GWAS decision intervals](coloc-intervals.md) reproduced all 68 passing comparisons and 565 published ranges. Reweighting the released evidence to the prior stated in the paper left two passes. Read the warnings about unavailable and invalid grids.

**Check the neutral baseline before interpreting zero calls.** The [GATK copy-ratio guide](gatk-copy-number.md) covers segmentation, native Java calling and the separate R006 workbook check. All 37 detailed totals agree. Churchill and study LOH calling remain open.

**Review prior sensitivity before interpreting H4.** [Java coloc analysis](coloc-prior-diagnostics.md) matched all 4,506 P212 calls and sensitivity fractions. Inspect the 152 comparisons with invalid probabilities and the separate Table S9 discrepancies.

**Check signed LD before fine-mapping.** [SuSiE RSS diagnostics](susie-rss-diagnostics.md) run in Java. Review allele-switch flags separately from residual outliers. The optional one-pass LD update follows the R045 script.

[Infer PRS-CS posterior weights in Java](prs-cs-native.md) with `prs-cs-tools --engine native`. Check GWAS ancestry, the LD panel, sample size, global shrinkage and stability across seeds. Use the score export only after reviewing allele alignment.

**Combine scores by participant.** The [PLINK 2 and Java score workflow](plink-score.md) applies PRS-CS weights, checks the scored alleles and sums the chromosome reports. Require all 22 autosomes for genome-wide scores. For P088, remove the effects of ten ancestry PCs before standardization.

**Check dosage retention and fit status.** The [PLINK 2 workflow](plink-dosage.md) runs dosage regression, clumping and LD, with separate Java cohort screening. Review [16 study records](plink-dosage-papers.tsv) before choosing a model or reference panel.

**P203 population-specific fine-mapping.** [Compute regional LD matrices](plink-ld-regions.md) with --maf-gt 0.05. Supply the regions and match each matrix to its own counted alleles.

**P180 population curves.** The [LD-decay guide](plink-ld-decay.md) gives both published bin widths. Check the rank bound and defined-pair counts before comparing panels.

**Check allele order before using an LD matrix.** The [Java PLINK LD command](plink-ld.md) exports signed or squared correlations, paired counts and marker order. See the [13 study uses](plink-ld-papers.tsv) for panel requirements and differences between strict and inclusive cutoffs.

**UMAP in Java.** Use [the native engine](umap-native.md) for numeric matrices, precomputed distances and weighted graphs, including BBKNN output. The [earlier review](umap-native-papers.tsv) covers 47 uses in 46 papers. The current catalog includes 48 uses in 47 papers. The Python adapter remains the default. The catalog counts UMAP once.

**Check cohort overlap before pooling.** The [Java METAL command](metal-native.md) supports fixed-effect and sample-size analyses, genomic control before and after pooling, frequency summaries and heterogeneity. For shared participants, review [sequential correction](metal-native.md#account-for-shared-participants) and check the frequency denominator before interpretation. See the [METAL cross-reference](metal-native-papers.tsv) for the 29 current papers and the retired P076 row. See the guide for the G845 rounding difference.

**Check the six P127 differences.** [REMETA and SuSiE conditioning](remeta/README.md) covers two-stage ACAT and selection of conditioning variants from fitted credible sets. Java matched REMETA 0.9.0 on all 294 combinations of printed study components. Six recomputed totals differ from the published table by more than 0.0001 on the −log₁₀(P) scale. No significance call changed at P < 2.5 × 10⁻⁶.

**Check the heatmap inputs and labels.** [Grouped heatmaps](seurat-groups/heatmap.md) reproduce the P160 panel scores from the original object. P094 uses the authors’ visible marker previews and independent synthetic plotting controls. Obtain the processed matrix, marker tables and positional scaling before claiming a study reproduction. Check the positional annotation mismatch.

**For P230, preserve the released iBAQ values.** [Native denominator checks](ibaq/README.md) matched all 2,253 eligible group counts in two independent human studies. Dividing published intensity by count missed 5,950 values in PXD047765. [Using the original feature assignments](ibaq/evidence.md) with study-specific charge selection reproduced all 13,555 values in the two public exports within tolerance. Neither study establishes P230 settings. Keep licensed MaxQuant execution pending.

**Check software scope and licensing before execution.** [Release search](catalog-20261220/release-review.md) now distinguishes versions attached to different analyses. The P014 and P144 MaxQuant releases are searchable. Keep licensed searches skipped and leave the Andromeda and MaxDIA editions unresolved. Use `--snapshot 20261215` for the earlier edition.

**For P234, verify the cross-tissue key and keep the Figure 2D difference visible.** [Java grouping](colocgroups/README.md) matches all 11,301 deposited joint groups. The QTL-only graph yields 96 fewer e-only and 77 fewer pc-only groups than plotted. Seek the exact intermediate files. Check WARNINGS.md for posterior totals before reusing the data.

**Use observed estimates only for [LDSC liability conversion](ldscliability/README.md).** Verify the sample case fraction, target population prevalence and admission of all source fits. The converter keeps negative h² estimates. Check WARNINGS.md for zero standard errors and out-of-range values.

**For LDSC, check A1 and N before fitting a model.** [Java summary preparation](ldsc-munge/README.md) preserves study allele orientation when it checks a panel. Choose complete.sumstats.gz for rg-batch and review qc.tsv. The R036 comparison uses a fixed sample size and a chromosome 1 excerpt. The original per-variant sizes remain unknown. If a file is unavailable, SKIP3 names the input to restore. On FAIL2, correct the reported issue and retry in a new directory.

**PLINK 1.90b6.21 on Windows can disagree on tied leads and fail on multiple reports.** [Java PLINK clumping](plink-clump/README.md) matches the two 2026 releases on the tested cases and all three builds on the BridgePRS example panels. Check missing-index.tsv and the panel ancestry. To assess the actual study version, supply --compare-plink with the genetics executable and check differences.tsv. If an original comparison fails, resolve the error before claiming version agreement.

[Native Seurat sums, averages and dot plots](seurat-groups/README.md) accept one supplied matrix. **Verify the count layer for P187.** The dXbg comparison preserves fractional values for all observed donor groups. P200 still needs the original cell annotations and display settings to reproduce Figure 4. Read WARNINGS.md and check cell labels and group order before interpretation.

**Skipped analyses.** MaxDIA in P014 depends on the unavailable licensed MaxQuant installation. P040 CyTOF 7.1 and R046 NIS-Elements describe instrument acquisition, which requires the relevant hardware and software. A downstream image analysis cannot verify acquisition. Keep LoupeR pending until the user supplies a licensed installation and eligible 10x inputs.

[Native Seurat module scoring](seurat-module/README.md) supports a single normalized layer and explicit feature lists. For P167 use the four labeled state signatures in workbook sheets 8 and 11. The in-house lineage lists remain unresolved. The comparison uses public PBMC data with Seurat 5.6.0. Validation against the original CosMx analysis and Seurat 5.0.1 remains open.

**P072 standard errors need review.** [Native PLINK 1.9 meta-analysis](plink-meta/README.md) matched three executables on 22,945 shared markers from independent public cohorts. The two-sided inverse-normal reconstruction differed from all 152 reported random-effects standard errors beyond rounding. Preserve the workbook values. Seek the intermediate tables and original cohort inputs before attempting a study refit. The existing PLINK label retains its primary adapter status.

[MAGMA comparison for P035](magma-celltyping/ASSOCIATIONS.md) checks 180 existing tests. For the 30 focal comparisons the two correction families gave identical decisions at 0.05. Changing the model changed several decisions. Keep negative coefficients and the published averages visible. The original cell-type datasets and exact adjustment scope remain unavailable.

[Java Seurat marker check](seurat-wilcoxon.md) covers 840 raw rows from eight saved synthetic examples. Run `signac-tools --workflow markers --request analysis/verify-request.json` outside the capture directory. Inspect `native_wilcoxon_rows` and failed comparisons separately. Only unsampled Wilcoxon groups qualify. The archived altered probability now fails verification.

The 20 December edition includes 250 papers from Nature (66), Nature Genetics (104) and AJHG (80). It records 4,284 uses across 3,889 paper–tool pairs and 1,023 labels. Observation rows link the described operation to an article, supplement or released analysis code. [Papers and tool use](catalog-20261220/README.md)

The [R047 Java locus command](catalog-20261220/README.md#uk-biobank-single-cohort-top-hits) implements single-cohort peak selection and records every variant decision. The [December 15 snapshot](catalog-20261215/README.md) retains P017 and the five labels unique to it. Use `omics-catalog search --snapshot 20261215 --paper P017 --out NEW`.

[R004 endometriosis GWAS](heca-fgwas/README.md) prepares the GRCh38 summary table, computes regional evidence with explicit priors and plots supplied estimates. Check the assembly, prior settings and partial-panel warning. The original cell-type fit remains unverified.

[P021 cortical gene selection](pge-dlpfc-h5ad/README.md) filters aligned X and raw genes with AnnData, then ranks variable genes by Source in Java. Supply log expression and check the raw feature order. The public comparison uses two independent cortical sections. The original cohort requires separate access.

[Native study tables](pandas-tables/README.md) reproduce the P011 shared conditions, P209 map and R046 sample tables. Check annotations before reading P011 overlap counts. Keep the observed order of atlas cells for first nonmissing ages. Inspect the insufficiency flags and confirm the age filter matches the intended cohort.

For [R047 cross-ancestry collapsing analyses](ukb-collapse-meta/README.md), supply aggregate carrier tables to `ukb-collapse-meta binary --input TSV --out NEW` or coefficients and standard errors to `ukb-collapse-meta quantitative --input TSV --out NEW`. Check how many strata contributed. A single eligible stratum uses Fisher’s exact test or a Wald test. Multiple strata use exact conditional Cochran–Mantel–Haenszel inference or fixed inverse-variance weighting. Compare the refined odds ratios and limits when precision warnings appear. The continuity-corrected and uncorrected asymptotic results are separate diagnostics. These checks start after carrier assignment and cohort modeling.

[Offline catalog search](omics-catalog.md) is included in the current JAR. Run `java -jar omicsmatic.jar omics-catalog search --tool PLINK --out plink` with your actual JAR name. Read `tools.tsv` for prerequisites and `observations.tsv` for the reported uses and version citations. The search does not run the analyses.

[Array VCF transport](catalog-20261220/README.md#compress-and-index-sorted-array-vcfs) uses `ukb-array-index --input sorted.vcf --out NEW` to compress and index an already sorted, plain array VCF. Store the BGZF file and its TBI together. This covers the R047 array step. Keep the separate Vanguard CRAM role pending.

[Structural variant merging](catalog-20261220/README.md#merge-structural-variant-sites-with-svimmer-01) uses `svimmer --input files.txt --chromosomes chr20 --out NEW`. Supply one VCF per line. The output contains sites for subsequent joint genotyping. Check tie warnings and the upstream STDDEV_POS header before consuming the file.

[Lane QC](catalog-20261220/README.md#assess-sequencing-lanes-with-bamqc) uses `bamqc counts` for 13 Java counters and `bamqc assess` for Table S24. For full reports use `bamqc run` with a private deCODE v1.0.0 installation, matching FASTA and Python with SciPy. Check EXCLUDE and REVIEW before merging. The three original flag sets are separate from the study decision.

[Human sample contamination](catalog-20261220/README.md#check-human-sample-contamination-with-read_haps) uses `read-haps --input sample.bam --markers reliable.txt --vcf sample.vcf.gz --out NEW`. Supply the matching BAI. Only included marker pairs enter the score. **NO_RESULT** means the reported fractions are undefined. Disregard the original failure label in that case. Use `--freemix-percent` for a separate study check when an independent estimate is available.

[Sanger demultiplexing](catalog-20261220/README.md#demultiplex-sanger-reads-with-bambi) uses `bambi decode --input reads.bam --barcodes tags.tsv --out NEW` for Java decoding. To convert a lane with `bambi i2b` or `bambi run`, supply the matching original executable and edition. Check unassigned templates in group #0. If the runtime is unavailable, skip lane conversion.

[Chromosome X sample QC](catalog-20261220/README.md#check-chromosome-x-heterozygosity) uses `gvcf-sexcheck --input sample.vcf.gz --panel chrX.tsv --out NEW`. Supply called genotypes including reference calls and a build-matched panel. The Java command implements the published ratio rule independently. **NO_RESULT** means the sample did not meet the site or coverage requirements. Review exclusions and panel selection before using a classification.

**CCS edition warning.** R032 used Revio CCS 7.0.0 on the instrument. [Audit the unaligned output](catalog-20261220/README.md#check-pacbio-ccs-reads-and-generate-sequel-ii-consensus) with Java. The generation adapter requires compatible Sequel II subreads and standalone CCS 6.4.0. Requests to generate Revio reads return SKIP3.

**Seven Bridges hosted execution remains pending.** Run `sb-task rheo-validate` on a local export first. Check every LOCAL_PARTIAL or PARTIAL result. Verify file and folder IDs, project and volume access, list elements and custom inputs before requesting a run. Correct invalid defaults or supply a valid override. No account or Python is needed for this local step. The [RHEO client guide](sevenbridges-rheo.md) covers package checks, explicit single-run submission, status and state. Use your own activated EU account and authorized package. Check any uncertain submission on the platform before retrying because it may incur charges. The [local R047 decision table](catalog-20261220/README.md#apply-the-r047-main-phase-sequencing-checks) uses existing sample measurements. Use fractions, verify the 1% FREEMIX interpretation and review missing results before proceeding. It does not submit jobs, run RHEO, access participant reads or require a cloud account.

**Dorado and Rerio have separate prerequisites.** For P110 R10.4.1 reads, [run Dorado 0.7.2](catalog-20261220/README.md#basecall-and-align-r1041-reads-with-dorado) with a permitted installation and the two specified models. For the older R9.4.1 batch, [check the Rerio model](rerio.md). Keep Guppy 6.5.7 execution skipped until a licensed installation and the required study inputs are available for validation. The Dorado comparison uses selected study signals only.

**[Sequenza](sequenza.md) fits tumour purity, ploidy and allele-specific copy number.** Supply matching segments, use the study version and inspect all grid peaks. The optional R extraction is validated for the hg19 example only. P042 used GRCh38. Its separate ERBB2 comparison starts with supplied measurements. For P137, [hla-copy](hla-copy.md) calculates LOHHLA statistics on prepared measurements. Verify ploidy, retain missing calls and review discordances manually. Use [polysolver](polysolver.md) for prepared allele scores, profile comparison, genotype benchmarking or exported MuTect tables. Review all ambiguous calls and incomplete profiles. Skip original matched-pair execution until suitable inputs and runtimes are available. A zero minor copy number is a candidate loss only.

**CancerVision remains skipped.** The [P042 Java audit](catalog-20261220/README.md#review-p042-somatic-evidence-per-caller) checks supplied measurements for each caller separately. Verify the reported tumour VAF upper limit of 0.05 and supply missing evidence before interpreting the decisions.

**Original Isis execution remains skipped.** [Align human panel reads](isis.md) using the matching manifest. Confirm its strand convention, assembly and historical profile before reviewing competing targets. The R006 manifest is unavailable.

**Original Tapestri processing remains skipped.** [Check single-run human v2 DNA exports](tapestri.md) before R006 clone tracking. Review stored disagreements, then supply independent marker annotations.

**Churchill execution remains pending.** [R006 exome burden](catalog-20261220/README.md#calculate-r006-exome-mutation-burden) uses the filtered MuTect2 VCF and measured exome size. Confirm the unit and check outside-BED warnings. The tumour mutation burden calculation is separate from subsequent somatic SNV review.

**RTG comparisons require matched samples and reference coordinates.** [rtg-eval](catalog-20261220/README.md#compare-single-sample-vcfs-with-rtg-tools) uses the original vcfeval and retains separate true-positive counts. For P247 the [separate vcfmerge command](catalog-20261220/README.md#merge-human-vcfs-with-rtg-tools) requires RTG 3.12.1. **Review input order and collisions.tsv.** Default merging can keep only the first genotype, even when missing. Use separate mode to retain both records. Skip when the matching runtime is unavailable or installation is disallowed. R047 lists 3.8.4 with no identified subcommand. Supply prepared VCFs.

**Keep Isabl exports and credentials private.** [P011 and local Mondrian jobs](catalog-20261220/ISABL.md) describe read-only result lookup and local execution with pinned inputs. Only CREATED or STAGED jobs may start. Check jobs.tsv and WARNINGS.md before using partial results. The validation uses public measurements and synthetic analysis records. The hosted deployment remains unverified.

**P040 requires the original measurements for study replication.** [ABI export analysis](catalog-20261220/README.md#analyze-archived-abi-expression-exports) calculates SDS 2.3 RQ detector statistics and estimates crossings on separate 7500 v2.3 Delta Rn traces. ABI SDS 1.5.1 execution remains unavailable. Review flagged wells and missing calls. With individual ACTB and HPRT1 Cq values, use `abi-sds references` and pass `cycles.tsv` to geNorm. If thresholds or measurements are missing, skip the affected comparison.

**Keep the operating system and binary fixed for exact ART comparisons.** [ART Illumina 2.5.8](catalog-20261220/README.md#reproduce-the-art-illumina-human-benchmark) reproduces the original per-haplotype schedule on public human excerpts. The Windows and Linux releases differ even with identical seeds. If installation is unavailable or disallowed, skip simulation. The native plan, paired-read checks and four published quality summaries run independently. The original 44 whole-genome simulations remain unverified.

**Review the reference adjustment before using Immuannot.** [Immuannot e8da19c](catalog-20261220/README.md#annotate-human-hla-and-kir-assemblies-with-immuannot) uses a verified temporary copy with two corrected separators on the supplemental HLA00895x line. Keep the original archive. Skip annotation if the pinned Linux installation is unavailable. Native Java can convert existing GTFs and compare per-copy predictions. The older HPRC release differs from the P247 baseline on 499 of 2,976 shared sample–gene pairs. The score replay uses archived predictions. The original cohort GTFs remain unavailable.

**Check the DNA reference before calling HLA or KIR.** [T1K 1.0.5](catalog-20261220/README.md#call-and-review-human-hla-and-kir-with-t1k) runs with the pinned Linux runtime. Skip execution if installation is unavailable. Java can separately convert existing genotype and representative tables and summarize archived per-copy scores. The archive yields the published full-match rates with a reconstructed 40-sample intersection. The exact study index versions remain unknown.

**Check the reference assembly and counting threshold.** The [Java Jellyfish operations](catalog-20261220/README.md#count-human-reference-k-mers-with-jellyfish) provide canonical counts, raw queries and Locityper 0.18.0 off-target counts for P247. A filtered singleton can appear as zero in a raw query. The example uses the guide settings. Verify the panel order and retain the database metadata. The chromosome 21 comparison uses constructed haplotypes.

**Review duplicate losses before comparison.** [vt-prepare](catalog-20261220/README.md#prepare-human-vcfs-with-vt) runs the P247 preparation commands with vt 0.57721 and BCFtools and tabix 1.21. Leave 1KGP undecomposed. Check the selected mode and original genotypes when the aligned step fails or duplicate records are removed. Missing prerequisites skip the run. Follow WARNINGS.md before using prepared.vcf.gz.

**Check coverage before interpreting Dipcall output.** [dipcall](catalog-20261220/README.md#call-variants-from-two-human-haplotype-assemblies) uses the original 0.1 Linux kit for paired human autosomal assemblies. Inspect the BED and phased VCF together. R047 lists the version. Its exact command remains unknown.

**Task starts can incur charges.** [sb-task](catalog-20261220/README.md#manage-a-seven-bridges-task-with-the-python-client) uses sevenbridges-python 2.11.2 for draft creation, a single start or a status check. The original client was tested on local HTTPS only. For live use supply a private authorized EU token and a verified deployed app revision. Check platform state before retrying.

## Check the exit status before using results

| Terminal status | What to do |
| --- | --- |
| **SKIP3 · analysis skipped** | Restore the named file or install the required program in a permitted environment. If installation or licensing is unavailable, leave this analysis skipped and continue with independent work. |
| **FAIL2 · analysis failed** | Read the diagnostic and run log. Correct the input, configuration or runtime error, then rerun in a fresh output directory. Discard incomplete results. |
| **Exit 0 · completed** | Review the warnings and the command guide. Check which data, settings and outputs the comparison covers before interpreting the result. |

[Java MaxLFQ](maxlfq.md) uses prepared peptide signals or two matching exports. The independent Ratio2 check found 655 Java-only and 497 release-only positives. Check support before using the profiles. The P029 article reads “maxLGQ”, so keep that attribution uncertain.

**Licensed analyses skipped.** MaxQuant remains pending in four papers. For P144 the [observed protein groups and razor comparison](maxquant-inference.md) leaves two shared peptides unresolved. Inferred uniqueness changes 212 matched group totals. Use the [original assignments](maxquant-tmt.md) for published totals. The three MSFragger papers now have a [native fragment score and export audit](human-fragments.md). The control results differ substantially from the original searches. Check the withheld matches and the differences in rank. Both Andromeda papers also used MaxQuant. The [native 2011 Andromeda score](andromeda.md) requires per-rank counts. The P144 export check retains different candidate orders and ambiguous mass assignments. Original search and FDR estimation remain unverified. Keep these searches and BCL Convert skipped without a permitted runtime and eligible inputs. Cell Ranger was excluded by request. [Prepare P087-style RNA inputs](louper-export.md) with the native barcode alignment and optional R Matrix check. Keep LoupeR 1.1.4 export pending. Users must provide their own [licensed 10x runtime](https://www.10xgenomics.com/products/loupe-browser/downloads/eula) and eligible data. CIBERSORTx and Gurobi require your own licenses and private runtime configuration. Preserve the original tool and edition in the catalog when a run is skipped. Inspect the command’s warning file for the required installation, input or reference.

**[PLINK runs of homozygosity](plink-roh.md)** adds a native Java scan of autosomal BED sets with per-sample totals, segments and marker coverage. P045 gives no exact settings. P180 leaves the marker cutoff ambiguous. The guide gives both sensitivity checks and explains why a frequency filter can retain markers with no called founders.

**[DuplexPipe](duplexpipe.md)** processes paired P036 FASTQs through stringent VarDict calls. The native pair filter and literal pileup counts can also run separately. Verify the layout, bed and reference. VEP annotation is separate.

**[Human precursor search](human-precursors.md)** enumerates human peptide candidates for neutral precursor masses and checks original MSFragger 4.1 assignments against an independent public control. Review the exact and I/L-equivalent assignments separately. Licensed MSFragger execution remains skipped for P027, P038 and P133.

**[P144 MaxQuant TMT10](maxquant-tmt.md)** reconstructs reporter impurity correction and PIF filtering from MS2 measurements. Aggregate exported evidence or peptides into protein groups using the recorded assignments. The licensed search stays skipped. [Compare protein selections](tmt-effects.md) for the deposited table and four reconstructions. The matched analysis holds the set of proteins constant when changing peptide assignment.

**[LUSH and wheat variant filtering](lush-dnaseq.md)** runs a pinned single-sample caller or genotyper and filters cohort VCFs in Java. Review sample.tsv and unresolved measurements. GTX joint execution remains skipped.

**[Shimao human lineage review](shimao.md)** fits an unrooted parsimony tree and checks supplied labels separately. Original mtPhyl 5.003 execution and deletion-based refinements remain unverified.

**[seqinr and transcript support](seqinr.md)** retrieves exact transcript records for numerical summaries. The two P223 junction commands map existing featureCounts tables or summarize previously measured counts. Never replace a versioned transcript automatically.

**[CellOracle](celloracle.md)** computes the R021 differentiation gradient and scores from supplied cell shifts, then summarizes score tables. The study workbook and the synthetic field comparison are separate controls.

**[Mouse mapping](mouse-mapping.md)** runs MashMap 3.1.1 and compares cumulative placement scores for P164. The P113 workflow builds a learned BWA-MEME index and filters EU-seq alignments. Check the control inputs and assembly scope before interpreting either analysis.

**[ChIP and VNTR motifs](chip-motifs.md)** pairs P013 summit and upstream intervals and runs historical MEME-ChIP or DREME on supplied sequences. P235 has a separate STREME 5.5.4 adapter and a Java check of the five words printed in Note S1. The original study inputs and settings are incomplete.

**[PanGenie](pangenie.md)** supports P109 population filtering, single-pass or indexed genotyping, cohort merge and bubble classification. P247 comparison uses the released counts across 256 loci. Check the two studies’ version discrepancies before choosing a runtime.

**[Grapevine structural variants](svim-asm.md)** covers both reported SVIM-asm releases, the two native vcfbub graph filters, per-individual Truvari comparisons and Java metric verification. Review version and option discrepancies before interpretation. Use the separate population stage for Method 6.

**[FlexiDot plots](flexidot.md)** compares each selected read to one reference locus or plots pairs from multi-FASTA in Java. R029 used 50-base words and pairwise mode. Check local coordinates, strand and the selected axis direction.

**[Cucumber structural variants](crop-sv.md)** runs cuteSV 2.1.1 and SVIM 2.0.0 individually on an existing minimap2 BAM, or applies the P248 filters in Java to their original VCFs. Check the caller-specific evidence and merge warnings.

**[Plant assembly alignments](mummer.md)** compares P102 or P248 FASTA pairs using NUCmer. Report the release, profile and filter choice, and check orientation columns before using the coordinate tables.

**[Structural variant merges](survivor.md)** compares ordered VCFs using SURVIVOR 1.0.3 or 1.0.6. Choose between the P102 article and script settings explicitly. P248 requires five prefiltered caller files.

**[PacBio structural variants](pbsv.md)** runs the original pbsv discovery and calling steps on one indexed BAM. Choose the paper release and read type. Inspect the VCF filters, sample and warnings before interpretation.

**[Long-read quality control](longread-qc.md)** runs Porechop 0.2.4 for trimming or HiFiAdapterFilt for whole-read exclusion. The latter checks for unintended losses from partial identifier matches. Review decisions.tsv before downstream use.

**[Human atlas imports](atlas-fastq.md)** use the original 10x bamtofastq 1.3.2 or NCBI fastq-dump 2.11.0 to recover paired files. For R046, confirm whether the SRA retained the barcode read before selecting a route. Missing programs skip the conversion.

**[JAFFA](jaffa.md) processes prepared report fields.** Rebuild a final table or audit the confidence labels and ranking of an existing CSV. Review omissions and changed rows before comparing callers. Raw caller execution remains skipped.

**[StainedGlass](stainedglass.md) displays identity heatmaps from existing self-comparisons.** P171 reports a 10,000-base window. Java writes square and triangular SVGs. The original R plotter is optional. Review boundary warnings before interpreting any panel.

**[PretextMap](pretext-map.md) converts binned counts into display levels.** Run single-level contrast, then [PretextView](pretext-view.md) for a static image. Check for undefined contrast before rendering. P164 also used binary map generation and manual review, which remain outside this scope.

**[Alistat](alistat.md) summarizes identity within previously aligned families.** P017 reports the mean, least similar pair and most distant member. The separate aggregate command weights each family equally. Check singleton and gap-only warnings.

**[NanoFilt](nanofilt.md) filters existing reads by length and quality in Java.** P217 used 800–1,800 bases and Q10. Check unrounded scores and summary fallback decisions before counting retained reads.

**[rustybam](rustybam.md) maps target intervals to query coordinates in Java.** P235 reports version 0.1.29. Supply existing BED and PAF files. Review every clipped, multiple and unmapped request before using any projected interval.

**[SAMBLASTER](samblaster.md) removes duplicates from grouped SAM files in Java.** R006 names version 0.1.25. P180 reports the operation without a version and describes a separate Picard step. Check the reference dictionary warning and existing 0x400 bits before interpreting removal counts.

**For [modcalls](modcalls.md), select the correct program and sequencing batch.** Use modbam2bed 0.9.1 for the separate 6mA and 5mC extractions. The Modkit 0.4.2 threshold applies to the later 6mA batch only. Use a permitted research runtime. When execution is unavailable, skip it and use the Java summary command for existing compatible tables. No valid coverage yields an undefined fraction.

**For [coloc-signals](coloc-signals.md), check each row of `comparisons.tsv`.** The original upstream engine requires R with coloc 5.2.3 or 6.0.3 and susieR 0.14.2. Skip the affected work if installation is unavailable. In a partial run only `OK` comparisons have reportable signal rows. An incomplete group has no maximum. A maximum can fall below the evidence threshold. Inspect its decision before reporting it.

**For `ldsc-tools rg-batch`, exit 2 or 3 can mean partial success.** Check `pairs.tsv` for each failure or skip. Use only the `OK` pairs in `correlations.tsv`. A diagnostic estimate alone does not qualify.

**An output folder alone does not indicate success.** Check `analysis-status.json` and read `WARNINGS.md`. In missing-file and invalid-input checks for Sitka, Adiposoft, FISH-quant and VasoMetrics, those files and `manifest.yaml` were the only outputs. The status file gives the exit code for automated runs.

For each command, run `java -jar omicsmatic.jar COMMAND --help` with your JAR path and the command name. Sitka inference needs the original library and Java 8. Adiposoft automatic segmentation needs the verified ImageJ and plugin files and a working display. You can process archived Sitka trees, measure reviewed Adiposoft labels, fit prepared FISH-quant candidates and measure VasoMetrics widths with Java alone.

## Implementation and publication

The [Boruta guide](boruta.md) covers R importance histories, externally matched or sampled Python runs and Java summaries of reported decisions. Confirm which cases and controls entered selection before using the selected columns for validation.

The [boost-model guide](boost-model.md) covers XGBoost holdout classification, repeated balanced evaluation and Java consistency checks for classification reports. Use separate rows for tree-count tuning. Read the limitations on class counts and model versions before comparing papers.

The [forest-model guide](forest-model.md) covers randomForest and caret fits, held-out predictions, comparison metrics and adjusted match probabilities. The P086 table differs from the one-sided binomial calculation in 13 rows. Check the analysis definition and the stated version before interpreting these results.

The [mixed-model guide](mixed-counts.md) covers count and proportion responses with glmmTMB, marginal comparisons with emmeans and residual diagnostics with DHARMa. Review the assumed subject grouping in P005 and P018. Two P018 juvenile comparisons change significance at 0.05 in the recalculation.

[Two-factor ANOVA](factorial.md) covers fixed and repeated designs, marginal comparisons and compact letters. Confirm which units are independent and which measurements are matched. The P006 source workbooks include conflicts between numerical inputs and exported statistics. Check the guide before relying on a comparison.

[PCA projection](pca-project.md) fits a dense numerical reference and computes ordinary and OADP coordinates on new rows. P116 reports this projection step for seven components. Confirm the feature names, units and reference scaling before scoring. The comparison uses the public package example. LDpred2 has its own separate implementation.

[Table tools](table-tools.md) import Excel or delimited files with R and transform prepared tables in Java. Use explicit join keys and check for duplicates and unmatched rows. In P153, Tables S6 and S7 have different identifier sets. Preserve the original names and check both directions before attaching metadata. The R043 check preserves all three source labels in the released order.

[Flow plots](flow-plots.md) draw category paths, weighted chords and supplied interval pairs. P086's table and figure have different category counts, P073's table has one more event than its text, and P165's original plotting weights are unavailable. Preserve the distinctions when interpreting the examples. The Circos subset was checked with original example data and R geometry. Perl execution was skipped.

[Study plots](study-plot.md) compare paired association summaries and display set intersections. R030 has 2,778 released plot rows and 2,777 rows in Table S9. Preserve the source row order for the ggupset comparison. P073 uses a different lead rule from the LocusCompareR default. The guide explains both rules and the limits of the public inputs.

[Model comparisons](model-compare.md) cover pROC, fmsb, cocor and boot operations across seven papers. Use fixed predictions for paired AUCs and supply the intended null for Nagelkerke R². Check the P120 sample counts, exclusions in P168 and the independence assumption for P244 before interpreting results.

[Perseus](perseus.md) adds numerical tests, column imputation and permutation FDR for prepared measurement tables. The catalog indexes P020, P144, P155 and P230. P155 leaves the exact procedure unspecified. P230 decisions vary with the variance model. Review the single P144 plot discrepancy, the unmatched names and the missing P020 sample in the guide.

[seqPattern](seqpattern.md) summarizes numerical event positions and per-record counts. It writes a reproducible SVG and handles the 3- and 10-position windows reported in P013. Reference 92 cites 1.16.0. The exact installed version and original position tables remain unknown. No sequence scanning is included.

[Fusion reports](fusion-reports.md) reads existing outputs from seven R006 callers. Java matched the EnFusion reference on five public reports and synthetic controls for all seven layouts. The workbook has 49 displayed groups across 80 physical caller lists. Grouping follows the five merged columns. All 49 groups reach three callers. These data do not establish participant counts or final retention. Raw execution of CICERO, FusionMap, FusionCatcher, JAFFA and MapSplice remains unverified.

**[SingleM](singlem.md)** calculates community recovery and known species percentages for P054 from prepared tables. Review unmatched sample identifiers and zero coverage before using a result.

**[sylph 0.6.1](sylph.md)** profiles prepared sketches with the original Linux executable. A separate Java command sums published P054 genome percentages across 5,518 clusters. Seven reference genomes lack matrix rows. See the guide for input checks and skipped-run diagnostics.

**[Bin Chicken 0.9.6](binchicken.md)** ranks samples by the count of shared qualifying targets in prepared tables. The ten places include the focal sample. Inspect ties at the selection boundary before comparing with another run. The original P054 selections are unverified.

**[CoverM 0.6.1](coverm.md)** calculates mean depth per genome from coordinate-sorted BAM files. Use the accompanying metrics to distinguish low coverage from missing references or zero eligible bases. The study reports the method and version. The original alignment inputs and full options are unresolved.

**[CheckM2 1.0.2](checkm2.md)** estimates completeness and contamination with the original version 2 reference. Compare completed reports with P054 using an explicit accession map. Review differences in assembly size before interpreting score differences.

**[Archaeal RNA counts](archaeal-rna.md) use barrnap 0.9 and tRNAscan-SE 2.0.9.** For P054 compare distinct type labels, undetermined calls and amino-acid coverage separately. Check the published genome status independently.

**[ChIP_Zwart](chip-zwart.md) processes paired hg38 reads and checks peak calls in Java.** P020 reports different tool versions from the released environment. Inspect the UMI convention, matched input and both q-value thresholds before interpreting results.

**[HyPhy](hyphy.md) fits one all-branch BUSTED model and checks P017 family dN/dS values.** Use full precision. The article and released workflow differ on tree construction and how to handle equality at 0.5. See both indicators before interpreting any results.

**[ETE3](ete3.md) aligns protein families with Clustal Omega and checks paired codons in Java.** The P017 ETE workflow emits a placeholder. Choose a separate protein or nucleotide FastTree run explicitly. The public family archives lack the paired coding DNA.

**[CLAPAnalysis](clapanalysis.md) reconstructs P027 paired read processing and computes 100-base windows and gene scores.** The original gene filter is unspecified. With all supplied genes, only 54 of 86 matched supplementary rows agreed on whether both thresholds passed. Review the comparisons before interpreting a pass.

**[Trailmaker](trailmaker.md) combines Parse expression exports and reports barcode ranks by sample and counts by well.** Keep sublibrary suffixes. The P158 replay checks a partition of deposited counts and the published initial QC rules. Supply processed files and review sample-specific cutoffs. Alignment, automatic calling and original hosted execution are skipped.

**[SPLiT-Pipe](splitpipe.md) converts supplied Parse count matrices and applies P085 filters to supplied corrected metrics.** Raw processing is skipped. Check repeated barcodes across batches before accepting the source-selected cells. The released integrated object cannot reproduce the original pre-filter population.

**[BD Rhapsody](bd-rhapsody.md) measures corrected expression and splits by supplied sample tags.** The experimental predictions disagree with 2,138 of 5,706 vendor calls. Retain the supplied labels. In the public P051 mouse object, the literal upper limit of 300 molecules retains no cells. Check the intended threshold before selecting cells.

**[P032 spectral counts](human-psm.md) compare 12 deposited human interact reports against the two published count tables.** MaxQuant and MSFragger searches remain skipped. Protein assignments and published counts differ. Review the sensitivity table before interpreting apparent agreement.

**[FusionMap human reports](fusionmap.md) support filtering, seed normalization, aggregation of verified fuzzy groups and comparison with paired gene intervals.** Check historical settings before applying them to a newer report. The caller version used in R006 remains unknown.

**[MapSplice partner annotation](mapsplice.md) assigns genes to existing human junctions and audits supplied symbols.** Check the GTF release and review ambiguous overlaps before combining reports. Original alignment and discovery remain unverified.

**[FusionCatcher 0.99.7c](fusioncatcher.md) merges prepared evidence, consolidates identical junctions, filters annotated results and summarizes candidate pairs.** The original filter transforms the earlier 25 transcripts into the exact 20-row release. The archived summary still reports 25. Use `--expected-summary` to check revisions. Read processing and effect prediction are outside this profile.

**[CICERO 0.3.0](cicero-fusion.md) ranks annotated human fusion reports.** Java reproduced all 495 fields of the archived final table. The 55-column reader retains the support ranks of unresolved partners while withholding their votes. Check the read length, reference build and warnings about descending partner pairs before using a result.

[LS-GKM](ls-gkm.md) evaluates supplied scores and fits small precomputed numerical matrices. All four P046 ROC areas match Extended Data Fig. 7d. [kipoi-veff2](kipoi-veff2.md) transforms supplied pairs and projects 919 channels onto six fixed axes in the P154 format. [Enformer](enformer.md) computes four-bin effects and checks thresholds. R040's workbook contains 19 absolute effects above 0.10 and two ties. The note reports 21. Keep the distinction at the reported precision. None of these operations runs a sequence model.

[wg-blimp](wg-blimp.md) computes sample means and combines numerical region reports from human studies. R031 Tables S4 and S9 have 16,403 rows. The browser selection, the paper's Methods criteria and the evidence still missing for each report are recorded separately. Do not infer minimum site coverage from mean coverage.

[AmpliconSuite](ampliconsuite.md) checks published R005 classes and supplied numerical profiles. Its 4,509 table rows cover a subset of the study. [MuTect](mutect.md) compares two interpretations of the legacy sensitivity calculation. Retain the observed difference between the published method and its spreadsheet.

[Flagger](flagger.md) fits a statistical model on histograms. Check the unresolved exclusion in P235 before using a retained count. [MitoHPC](mitohpc.md) reviews supplied numerical evidence and R036 sharing calculations. No command here processes raw assays or establishes individual study calls.

[RePlow](replow.md) reviews paired P165 evidence. The individual score definition affects retention. Prefer the strict sign check on original reported scores if available. The 844 pairs in Table 5 are a separate comparison of fraction columns. [Pisces](pisces.md) implements the numerical quality calculations on supplied counts and compares P056 group means.

[VarScan](varscan.md) reviews human leukemia panel statistics and R006 exclusions. The published FLT3 percentage in one cohort is incompatible with the stated denominator at its reported precision. [LoFreq](lofreq.md) checks the R019 probability calculation and ArCH control comparisons on supplied summaries. These commands do not process raw assays or reproduce original individual calls.

[Public file lookup](srapath.md) reads supplied R046 human study metadata. Nine listed locations agreed with the anonymous alternatives. The 16 FASTQ-only runs yielded SKIP3. Neither availability nor historical run selection can be inferred from metadata.

[SafFire](saffire.md) draws existing human summaries for P235 visual review. Its validation compares the public example with historical drawing code. [PretextView](pretext-view.md) renders prepared numerical levels with P164 palette and contrast behavior. A flat control can still show faint contrast from binary32 rounding. Both displays are static.

[DIRECT-NET](direct-net.md) implements the P153 notebook regression on supplied numerical observations. Its two overlap options distinguish the final attempted group from the accepted groups. The Java benchmark reproduces the three published precision-recall summaries. [STARE](stare.md) implements the P153 gABC arithmetic and checks 132 blood benchmark summaries. The pooled curve and the fixed comparison differ by four background observations.

[GoodPeaks](good-peaks.md) checks the P163 filters against the authors’ R calculations. The published label counts were available separately from the original measurements. [NRSA](nrsa.md) uses DESeq2 for the gene-body comparison and Java for the first-change rule. The historical wrapper remains unverified.

[Cohort burden](cohort-burden.md) implements P103 equation 21 on supplied group and background distributions. All 18,394 rows of Table 6 match for the three tested decisions using published probabilities. The final count of 442 agrees with the abstract. The Results section gives 410. Keep the count-only sensitivity check separate.

[Clone tracking](clone-tracking.md) compares numerical R006 clustering and initial parents with public SuperFreq routines. Review hierarchy violations and choose the single-cell filter rule explicitly. [Blood ensemble](blood-ensemble.md) checks previously calculated human caller summaries against ArCH criteria and measures R019 changes. Original Tapestri and LoFreq2 execution remain pending.

[Array genotyping](array-genotyping.md) uses supplied diploid cluster parameters and allele intensities. The R040 sample threshold is inclusive at 95%. The comparison uses public fitted models and synthetic intensities. Original samples and vendor preprocessing remain unverified.

[Protein inference](protein-inference.md) groups identified evidence and sums corrected areas with P044 volume factors. The 343 graph controls are synthetic. The 550 published ratios check only log conversion. [Tumor origin](tumor-origin.md) checks supplied numeric estimates and applies the R012 exclusions. Eleven of 62 rounded public examples are ambiguous. Research use only.

[Splice evidence](splice-evidence.md) checks supplied R042 and R044 scores. The R042 label comparison precedes SNP eligibility checks. One extra region hit needs separate review. R044 rescue checks use simulated controls. [Heritability partition](heritability-partition.md) uses supplied Nirvana annotations for R038. The whole-genome denominator from Supplementary Table 2 reproduces all 34 published enrichments within rounding. Neither workflow generates predictions.

[Imputed panel QC](imputed-panel.md) filters existing R040 summaries or dosages and R038 TOPMed and HRC + UK10K panels. Keep the MAF denominator, sample selection and hard-call rule explicit. [Metabolite burden masks](metabolite-masks.md) produces R010 inputs for REGENIE. Choose the pLOF and fifth-mask rules explicitly. These local operations do not perform IMPUTE4 imputation or access DNAnexus. The synthetic burden comparison used REGENIE 4.1.3. The study reports 3.1.1.

[LaDDR](laddr.md) calculates and projects per-gene principal components on quantified coverage tables for P181. Review the released code's coverage rule before reproducing an analysis. [MutPred2 score interpretation](mutpred2-scores.md) uses precomputed human scores. The different P174 supplement column labels agree at 11 tested positions only.

[Cohort rank comparisons](cohort-ranks.md) and [Fisher tests](cohort-ranks/R006.md) cover statistical operations reported jointly for SAS, R and Spotfire S+ in R006. Both software labels refer to the same comparisons. No proprietary runtime was tested. Keep the reported rounding discrepancies visible.

[External score validation](prs-validation.md) compares fixed predictions or supplied estimates by cohort and trait. Select the case rule explicitly. The R037 caption and analysis script differ. This local method does not access the All of Us Researcher Workbench.

[GenCall](gencall.md) calls normalized array intensities against an EGT model and provides the marker-major table for [zCall](../zcall.md). Validate the manifest and batch before using the scores. [Population diversity](population-diversity.md) calculates diversity and differentiation from coded observations. Review undefined values and the missing-data rules before comparing windows.

[Atlas diagrams](atlas-diagram.md) draw editable reference, query and study summaries. The R046 article reports 271 donors. Supplementary Table 1 sums to 270. Keep the two totals separate. [SPIN signal comparisons](spin-tracks.md) use existing numerical tracks. Confirm the signal scale and specify how gaps should be handled. The HFFc6 data server declined the original requests, so the published heatmap remains unverified.

[ChiaSig](chia-loops.md) runs the original caller across six or twelve combinations and reports exact agreement on anchor intervals. Pick the grid explicitly. The native score command accepts fitted margins. The paper leaves the version, matching tolerance and use of mixed count thresholds uncertain.

[IMC preparation](imc-prepare.md) converts a region text export to calibrated images. Review the 50 µm study crop and the 500-pixel project crop separately. [Mesmer mask processing](mesmer-masks.md) uses four supplied score planes. The model that generates those scores is outside this command. [OMERO review](omero-review.md) renders selected image planes offline. Synthetic checks cover the indicated calculations. Review the study settings and masks before applying the workflows to real images.

[Pathway grouping](pathway-groups.md) separates the spatial study’s raw P selection from its display thresholds. Keep the measured background and gene-set order with the analysis. Three GO comparisons changed membership when ties were resolved in reverse order. [Cancer profiles](cancer-profiles.md) preserves both sources of category evidence where supplementary tables differ. The R function comparison uses oncoEnrichR 1.4.2. The paper cites 1.4.2.1.

[Nanowell review](nanowell.md) measures paired single-cell images. [Nuclear segmentation](xenium-nuclei.md) compares nucleus-only and expanded-cell assignments from a common set of nuclei. Both use independent image processing and synthetic checks. Review the masks before interpreting counts. The original SmartChipApp and Xenium vendor models remain unverified.

[Reporter quantification](reporter-quant.md) converts prepared numerical measurements into inputs for [protein groups](protein-groups.md). It checks TMT correction and iBAQ denominators. **MaxQuant remains pending.** The licensed searches were skipped. Provide measurements, lot-specific factors or observable counts as described in the guide.

[GPU atlas](gpu-atlas.md) uses two OpenCL searches from R020. The reference mapping command selects 100 Euclidean neighbors and scores labels with squared Jaccard weights. The clustering command builds 30-neighbor cosine graphs in RSS principal component space and uses CPU UMAP and Leiden. **The project has verified GPU neighbor searches. Original cuML and GPU Leiden remain unverified.** Supply a GPU with OpenCL 1.2 and double precision. Missing hardware or software skips the run.

[Tile projection](tile-projection.md) reconstructs mosaics from positioned TIFF tiles by channel and cycle. Review coverage and overlap settings. [TRAP histomorphometry](trap-histo.md) reports supervised osteoclast measurements and intermediate masks. [Micro-CT](micro-ct.md) computes cortical and trabecular measurements on calibrated isotropic label volumes. Review the measurement assumptions and labels before interpreting any of these results. The comparisons use synthetic images or volumes and publicly documented methods.

[SNVstory](snvstory.md) scores human germline VCFs against the published reference models. Compare the three continental probabilities separately. **Check the XGBoost integer profile before comparing runs.** The Linux and historical Windows input paths can produce different scores. [MuCor](mucor.md) summarizes prepared mutation calls with an explicit sample roster. All 24 [AML categorical comparisons](aml-statistics.md) matched published results. The authors list SAS, R and Spotfire S+ jointly, so the comparison leaves individual package attribution open.

[SNPolisher](snp-polisher.md) classifies prepared Axiom probeset metrics and applies the published Japonica NEO quality filters. [The gland annotation tool](gland-roi.md) supports manual tracing and calibrated counting on already measured cells.

[SIGNALS](signals.md) estimates allele-specific copy numbers from prepared bins. [PoSTcode](postcode.md) decodes measured spot intensities. [Imaris conversion](imaris-convert.md) writes calibrated IMS stacks using the vendor’s open writer. [Xenium transcript maps](xenium-view.md) show spatial positions with quality filters.

[LIANA+ causal fitting](causal-fit.md) can now prepare the R046 graph in Java. Use the full `network.tsv` with the eight retained output scores. The public files establish 746 retained nodes and 3,103 links. Restore the exact Monocyte weights before an original fit. **Gurobi users must supply their own licensed installation** and set `GRB_LICENSE_FILE` privately. If it is missing, the analysis skips. To run the separately tested SciPy solver, choose `--solver scipy` explicitly. The licensed solver remains unverified.

[Genetic and transcriptomic concordance](ldsc-expression.md) compares signed LDSC estimates and raw expression similarities across the same trait pairs. For P024, the mean across available subclasses matches the published aggregate ranks. Read the Figure 5 caveats before interpreting medians or subclass estimates.

[Batch genetic correlations with LDSC](ldsc-batch.md) compare all trait pairs or a specified list from separate GWAS tables. Each comparison uses its own SNP intersection and allele checks. The default estimates three free intercepts in one step. Select `--model two-step` explicitly to estimate intercepts with a cutoff of 30. Read `pairs.tsv` before using results. Only reportable fits enter `correlations.tsv`.

**[THORIN](thorin.md) now accepts VCF and BCF panels and can write indexed BCF scaffolds.** Select the paper or pipeline profile explicitly because they apply the 3 cM cutoff at different stages. For single-group targets, record the upstream build used. Java matched the compiled source. The bundled static executable produced different single-group segments on the synthetic tests.

[camel](camel.md) calls differentially methylated regions from existing HDF5 files. [Spot Tracker](spot-tracker.md) follows a single bead and measures displacement. [CORNETO](corneto.md) draws signed networks from fitted edges. Use a private copy of SpotTracker2D and ImageJ for tracking, and Graphviz for rendering.

[Sitka](sitka.md) processes published copy-number trees and runs the original inference model. Fresh estimates differed from archived trees. [Adiposoft](adiposoft.md) measures segmented objects and reviewed masks. [FISH-quant](fish-quant.md) fits three-dimensional spot candidates. [VasoMetrics](vasometrics.md) measures widths from line profiles. The image comparisons used synthetic data.

[sfaira](sfaira.md) harmonizes observation tables and applies optional HNOCA filters. [TissueTag](tissuetag.md) transfers grid annotations to Visium spots. [duoNovo](duonovo.md) classifies candidate variants in phased parent–child data. [NGCHM and infercnvNGCHM](ngchm.md) render fitted copy-number matrices as an interactive map. Check the guides for differences between the papers and the original packages.

[moscot](moscot.md) estimates displacements between age groups on a prepared embedding. Its two modes distinguish the published script from explicit formula weighting. [MicroAligner](microaligner.md) registers TIFF cycles by a shared channel. [DiAna](diana.md) measures overlapping areas on single-plane masks. [OpenComet](opencomet.md) measures individual objects from masks or intensity profiles and reports two median conventions.

[py-monocle](py-monocle.md) compares two published root-selection profiles on the P024 microglia embedding. [PyArrow](pyarrow.md) runs the released MILTON tabular conversions and projections. [tidyverse](tidyverse.md) prepares the MSK and DFCI cohorts and inputs for survival and propensity analysis. [SHAPMAT](shapmat.md) groups cases by their feature attributions and computes the elbow curve. Review these guides before interpreting or combining results.

[DiscoDivas](discodivas.md) combines precomputed polygenic scores with individual PC distances. [FigR](figr.md) compares correlations with supplied matched backgrounds. [ArchMap](archmap.md) calculates transferred labels and uncertainty from prepared summaries. [influential](influential.md) constructs directed graph tables and computes optional centrality measures. All four commands run in Java.

[scPoli and HNOCA-tools](scpoli.md) fit a hierarchical reference and map new cells with explicit exact CPU neighbors. [MultiVI](multivi.md) integrates paired RNA and accessibility profiles. [SCimilarity](scimilarity.md) embeds and benchmarks cells with a converted encoder. [TOSICA](tosica.md) evaluates classification on held-out queries. The numerical comparisons use synthetic cells. Check each guide for version differences and study limitations.

[Giotto](giotto.md) prepares count matrices under distinct paper and script profiles. [cellHarmony](cellharmony.md) matches expression profiles to a reference. [NeuronChat](neuronchat.md) estimates and compares communication networks. [MoChA](mocha.md) calls mosaic chromosomal alterations from prepared arrays and analyzes reviewed serial events. The public caller version could not be matched exactly to R019.

[ieugwasr](ieugwasr.md) computes signed LD matrices in Java and supports local clumping through PLINK 1.9. [plinkbinr](plinkbinr.md) locates an installed package binary. P177 lists both packages without identifying specific calls. The operations were checked independently on public and synthetic data.

[SPEAQeasy](speaqeasy.md) checks genotype concordance within and between assays. [recount](recount.md) quantifies gene expression and applies the coTWAS filters. [snapseed](snapseed.md) assigns hierarchical cell labels and distinguishes the paper’s scoring rule from the released code. [SpatialData](spatialdata.md) plots annotated boundaries and transcript coordinates and checks normalized expression in Java.

[RICOPILI](ricopili.md) screens autosomal genotypes using the iPSYCH wave-specific rules. [GO-Elite](go-elite.md) prunes redundant enrichment terms. [SCAMP](scamp.md) summarizes the fly activity records used alongside a human genetics study. [pertpy](pertpy.md) fits scCODA across reference cell types and tests for a strict majority. Check sampling diagnostics before interpreting any estimated effects.

[TelSeq](telseq.md) estimates human telomere length from alignments. [cellSNP](cellsnp.md) counts alleles at supplied sites by barcode. [SVRare](svrare.md) screens prepared familial inversions. [SigProfiler](sigprofiler.md) runs the original simulator and cluster classifier for a single tumor, then counts events across amplicon intervals. Review each guide for the exact input requirements and warnings.

[GWAS to Genes](gwas-to-genes.md) adjusts six-source scores for LD window and gene length or assigns previously scored genes to discovery signals. The original method workbook reproduced all 1,062 reported rankings and 18 unassigned signals. [POIBM](poibm.md) adjusts counts from two batches. [Mutation Significance Cutoff](mutation-cutoff.md) applies supplied gene thresholds. [tidygraph](graph-tables.md) converts attributed directed networks for plotting.

[SNPTracker](snptracker.md) updates rsIDs and reports exclusions. [mastR](mastr.md) aggregates cells into pseudobulk samples. [Regional maps](variant-maps.md) combines maps and sf for reviewed aggregate frequencies. [SAINTq](saintq.md) scores measured fragment intensities or selects existing interactions by strict BFDR. [Protein tables](protein-groups.md) supports downstream intensity analysis. MaxQuant, Andromeda and MSFragger search execution remain pending.

[HMMcopy](hmmcopy.md) estimates integer copy numbers in corrected single-cell bins. R021 uses [CellHint](cellhint.md) for label alignment, [ForceAtlas2](forceatlas2.md) for graph layout and [STRtree](strtree.md) for molecule assignment. [dittoSeq](ditto-seq.md) displays stored embeddings and group summaries. For R008, [scimap](scimap.md) counts radius-based contacts and [cell neighborhoods](cell-neighborhood.md) uses ten-cell windows. The ten published Figure 4d contrasts matched Welch tests of raw proportions. The linked guides distinguish public data from synthetic comparisons.

[PUMICE](pumice.md) selects and trains gene expression predictors. Four of 622 selections differ from a separate archived table. [INCOMMON](incommon.md) estimates single-sample mutation states and [PyClone-VI](pyclone-vi.md) fits longitudinal tumor data. For R021, [muon](muon.md) normalizes sparse counts and [SNP2Cell](snp2cell.md) propagates prepared node scores. [P011](destruct/ROLLING-QUALIFICATION.md) documents the existing PyRanges and statannotations replay. Check each guide for required inputs, runtime versions and validation limits.

[CoCo](coco-conditional.md) follows the released stepwise model. [MOFA](mofa.md) fits six views. [Seriation](seriation.md) orders expression profiles. [Bone enrichment](bone-enrichment.md) covers the study-specific RITAN and ReactomePA tests. [GenWin](genwin.md) estimates spline boundaries and window scores. P040 uses [asinh transforms](rrscale.md) and [seeded BiocParallel permutations](p040-spatial/IMCRTOOLS.md). Check each guide for the scope of reference comparisons.

[Bretigea](bretigea.md) estimates cell abundance. R015 excluded the neuronal estimate from adjustment. [RSQLite](rsqlite.md) stores the selected MODULE weights. [Atlas neighbors](atlas-neighbors.md) queries reference cells and integrates embeddings. [Nebula](nebula.md) fits sample-aware contrasts. [Gut plots](gut-plots.md) recreates three figure operations, and [lipid heatmaps](lipid-heatmap.md) clusters an allele-aligned effect matrix. Check the linked guides for reference data, synthetic checks and version limits.

[PGRM](pgrm.md) calculates R037 replication measures. [ukbtools](ukbtools.md) selects unrelated participants, [rbcor](rbcor.md) reads LD matrices and [otargen](otargen.md) retrieves the R043 archived colocalizations and maps them to study regions. [MAPIT](mapit.md) benchmarks marginal epistasis. Its controlled UK Biobank timing inputs are unavailable. The software check uses synthetic inputs.

[GWAS liftover](gwas-liftover.md) covers R042 point and allele checks and R040 BCFtools and transanno projections. Review rejected variants and missing statistics after a reference change. [SCENT](scent.md) checks P153 candidate pairs. [RRHO](rrho.md) separates the R045 paper and script comparisons. [BoostRFE](boostrfe.md) follows P023 prediction settings, which retain all predictors and include training observations in the summed predictions.

[R046 expression retrieval](tcgabiolinks.md) lists current open TCGA colon expression files and checks selected downloads. [ggbeeswarm](ggbeeswarm.md) plots neighborhood changes and [cNMF](cnmf.md) estimates expression programs. [DoubletDetection](doubletdetection.md) covers R045 doublet calls. [drc](drc.md) fits R002 response curves. Inspect cohort selection, versions and model-specific warnings before interpreting results.

[AltAnalyze](altanalyze.md) selects R006 markers and reports principal components. Random UMAP placements require a seed and an explicit choice of method. For R021, [EmptyDropsMultiome](emptydropmultiome.md) calls droplets from paired matrices, [AMULET](amulet.md) scores precomputed overlaps, and [Annoy and ISS-Patcher](annoy.md) find reference neighbors and impute unmeasured features. Review version, rounding and approximation warnings before comparing with study results.

[SelectSim](../selectsim.md) connects R017 panel matrices to co-mutation simulations and replication checks. Compare the article and notebook rules before interpreting the matched samples. [PhenoGraph](../phenograph.md) covers R008 clustering. [Genes2Genes](../genes2genes.md) aligns R046 trajectories. [LIANA+](../liana-plus.md) tests directed interactions and decomposes the expression matrix. Inspect convergence before using a fitted rank.

[Cell atlas analyses](../omics-integration.md) connects nine tool labels to five commands for P040 and R046. The examples verify phenotype summaries, neighborhood counts, volcano plots, marker annotation, epithelial cohort selection, trajectory binning, quality control, batch integration and bulk deconvolution. Keep scIB 1.1.4 separate from the scib_metrics notebook and isolate the incompatible pandas environments for scIB and SCTK. These comparisons use synthetic counts, metadata and public gene identifiers.

[Human family and expression models](../gwas-models-family.md) covers five new Java operations and one tested GCTB adapter. For R015, separate the final cis fit from site and cross-site association tests. For R023, check the screening population and coverage of sibling segments. For R037, supply aligned posterior draws and an appropriate LD panel. Review GCTB convergence across seeds. For R039, document the PC basis and cohort filter. These comparisons use synthetic or public software examples.

[GWAS reference panels and statistical methods](../gwas-reference.md) covers four new native commands and an extension to LDstore. R010 uses LDstore 2.0 for its genotype correlations. Its article label LDscore is retained as an alias. The released code adds three observations for BGENIX, QCTOOL and LDstore. The [comparison guide](../qctool.md) distinguishes original QCTOOL checks from independent dosage-correlation calculations. The historical GWAS Catalog snapshot and cohort-specific LD required for the original RNF14 analysis remain unavailable.

[Trait prediction and interactions](../trait-prediction.md) covers three new Java commands and two R adapters for R024, R037 and R040. Public MRI weights cover 464 features. Synthetic test panels and direct reference comparisons establish which calculations were checked. Independent validation on the original participants remains outside those checks.

[Association and population genetics](../cis-associations.md) covers native Java colocalization, three upstream adapters and ten previously integrated labels now published with tests. The existing GCTA binary mode also covers fastGWA-GLMM. The [public HDL comparison](../gpu-coloc.md) checks 26 signal pairs. The MR-link-2, MRLocus and MegaPRS comparisons use synthetic data. They do not establish biological replication.

[Quantitative study workflows](../quant-methods.md) cover seven newly validated labels and 25 previously integrated labels now included in the public build. The new commands cover multiple imputation, robust cis-eQTL fits, multinomial regression, latent trajectories and high-precision probabilities. Check the two reported lcmm versions, the MASS and robustbase difference and the R018 testing family before reusing results. The [Rmpfr guide](../rmpfr.md) retains the R040 Table S14 discrepancy.

The [statistical commands](../statistical-workflows.md) cover 17 labels in [43 papers](statistical-workflows/PUBLIC-STUDY-USES.md). Ten labels gained native operations. The other seven now have public source, including the mixed models used in ten papers. All 250 papers now have at least one recorded label with a public implementation. Match the specific command, release and inputs to the study before using that result as evidence of reproduction.

**Check before running** Read the [method limits and table checks](statistical-workflows/NATIVE.md), especially the R022 column warning. If a command reports SKIP3, supply the required file or install the named dependency in a permitted environment. For FAIL2, fix the reported problem and rerun in a new directory. Keep unavailable licensed analyses marked skipped. Review warnings even after a successful run.

[Reference workflows](../reference-workflows.md) now include LDlink, LDlinkR, cBioPortal and MACS2. The [MACS family review](reference-workflows/MACS2.md) shows how the two labels overlap across 26 papers. For R037 and R043, Java now selects a maximum unrelated set, estimates effective test counts and adjusts gene-level results. The new numerical controls use seeded data. Those two studies require original individual-level inputs to reproduce the cohort and locus results.

[Panel models](../panel-models.md) cover nine glmnet studies, five logistf studies, four GenomeStudio studies and three additional Java methods. The six labels occur in 17 distinct papers. Inspect the guides before reusing an operation. GenomeStudio requires previously exported calls. The new methods include entropy balancing, dominance analysis and forest plots with optional fixed-effect pooling. The unpooled checks use the six ancestry estimates in each of four published T2D plots. The balancing and dominance checks use seeded controls.

[Human GWAS methods](../human-panels.md) cover ukbnmr, HyPrColoc, LocusZoom and Java operations for Brown–Forsythe tests, deviation regression, paired study pooling and MR-PCA. Review the supported study operations and their limits. Several regional plots are identified by captions only. The variance and MR-PCA checks use independent controls.

[Tissue and cohort workflows](../cohort-workflows.md) cover human image regions, count models, Cellpose, AmpliconClassifier and FreeBayes. Check version and study limitations before reuse. The sp and MASS comparisons start from public cell centroids and region counts.

[Quantitative trait models](../trait-models.md) include GenABEL, Haploview, DAVID and two MPH releases. Java supports one-step Haseman–Elston regression and joint GREML-LDMS for prepared disjoint matrices. Check the GenABEL boundary warning and the MPH zero-start restriction before interpreting results.

[GWAS models and sample checks](../gwas-models.md) cover CC-GWAS, EMMAX, IRanges, VerifyBamID, VerifyBamID2, winnerscurse, genpwr and lassosum2. Inspect the original version, effect scale, LD alignment, convergence and study-specific exclusion rules. The public table checks retain the discrepancies in replication power.

[Trait evidence and clustering](../trait-evidence.md) covers PHM, PEACOK, OncoKB, linear mediation, nested model tests, polygenic score permutations, marker mixtures and variant clustering. The guide distinguishes the public study summaries from the original sample-level analyses. Check the PHM convergence diagnostics and the SelectSim scope before using results.

The [current source backlog](public-source-backlog-20261220.tsv) is empty. Prioritize remaining tools with documented roles and accessible study data. Check software versions, permissions, controls and dependencies.

The [imaging commands](../imaging-workflows.md) cover calibrated image export and measurement, longitudinal registration, contour and landmark operations, nonnegative fitting and multiplex background correction. Imaris and MATLAB each appear in nine papers. Six newly qualified labels support these workflows. Review the [20-study crosswalk](imaging-workflows/PUBLIC-STUDY-USES.md) for the operations that still need external measurements or manual decisions.

The [imputation commands](../imputation-workflows.md) cover returned results, dosage calls, X-chromosome partitions, and selected phasing and haplotype operations. [BGENIX](../bgenix.md) indexes and extracts reference variants. The [study guide](imputation-workflows/PUBLIC-STUDY-USES.md) distinguishes use of a reference panel from submission to a named service. Live imputation and access to restricted study cohorts remain separate.

Within the December 20 selection, the integrated toolbox has qualified operations for 901 labels, including 502 native Java and 399 upstream-adapter labels. Those labels account for 3,925 recorded uses and 3,551 paper–tool pairs. Another 23 entries are aliases of qualified families. The [status table](catalog-20261220/implementation-status.tsv) lists 11 missing labels and 8 awaiting project review.

All 901 qualified labels in the 20 December snapshot link to implementation source on public main. The [five newly published commands](catalog-20261220/README.md#inspect-five-existing-analysis-outputs) include Flye, Pilon, GTDB-Tk, CentriMo and Winnowmap. Their Java operations handle existing outputs. Read the linked guides before invoking original software. [Check a catalog against a Git tree](../../tools/literature/verify_public_implementation_paths.py)

GeneOverlap now implements pairwise and matrix comparisons plus an adapter to the original Bioconductor package. The three papers report different levels of detail about version and background. [Command and warnings](../geneoverlap.md) · [Comparison with upstream](geneoverlap/QUALIFICATION.md)

The December 24 catalog records 61 R stats observations across 39 papers. The native group comparison fits Gaussian common-mean and group-specific models with optional prior weights. Specify the ANOVA test and dispersion when comparing historical results. [R stats commands](../r-stats.md) · [Diabetes GWAS](https://doi.org/10.1038/s41586-024-07019-6)

GRNBoost2 now ranks expression-based TF–target links with the original Arboreto 0.1.6 package. It accepts dense and sparse expression matrices and runs independently of downstream motif pruning. [Installation, warnings and examples](../grnboost2.md) · [Settings from all four studies](grnboost2/STUDIES.md)

GLnexus now has a command for joint genotyping with the original 1.4.1 binary. The three catalog papers differ in how they chose the cohort and filtered alleles. [Installation and usage](../glnexus.md) · [Study settings](glnexus/STUDIES.md)

AnnData supports creating, round-tripping, concatenating, subsetting and aligning H5AD matrices through the original Python library. The catalog identifies which of the 16 studies used those operations and which described AnnData as a data container. [Commands and warnings](anndata/README.md) · [Study-by-study uses](anndata/PUBLIC-STUDY-USES.md) · [Public data and validation](anndata/QUALIFICATION.md)

Pegasus now has native Java count normalization and commands for the original single-cell software. Five studies account for 22 uses across four reported versions. The P024 comparison covers all 959 nuclei from one published donor and quantifies the difference between the Methods and the released code. [Commands and warnings](../pegasus.md) · [Five-study crosswalk](pegasus/STUDIES.md) · [Public count comparison](pegasus/P024-NORMALIZATION.md)

CellRank now exposes native CytoTRACE scores and transition matrices with hard or soft thresholds. Five studies used CellRank, including three that specifically used its CytoTRACE method. Across 295,141 cells from the facial-development atlas, the 56 cluster means reproduced the reported age correlation to four decimal places. P161’s CellRank 1.5.1 absorption-probability workflow and R046’s combined-kernel GPCCA, fate and driver workflows remain separate implementation tasks. [Commands](../cytotrace.md) · [Study crosswalk](cytotrace/STUDIES.md) · [R046 public-data comparison](cytotrace/R046.md)

Matplotlib now has four public commands covering cluster agreement, QTL discovery curves, spatial concordance and original rendering. All 361 Java adjusted Rand scores matched independent calculations on 6,373 lung-tumor cells. The released Pan-GI sample counts matched the 14 plotted locations to within half a sample. [Command guide](../matplotlib.md) · [All 13 papers](matplotlib/PUBLIC-STUDY-USES.md) · [Atlas precision and comparison](matplotlib/R046.md)

The historical forearm-fracture PASCAL follow-up compared public memberships for every pathway shown in Figure S4. Nine of 20 scores fell within figure-reading precision under each historical Reactome definition. Exact membership replay remains skipped. [Public references, results and required inputs](pascal/FOREARM-PUBLIC-REFERENCES.md)

The survival commands cover 15 recorded uses in 11 papers. The same public entry point also supplies previously qualified operations for survminer, maxstat and ggsurvfit. Both the Java and original R Cox commands accept named contrasts. The original adapter can also test proportional hazards by term and export event-level residuals. [Survival commands](../r-survival.md) · [Study settings and results](r-survival/PUBLIC-STUDY-USES.md)

The multcomp commands compare treatments with a control or test a family of correlated model contrasts. Three studies document its use. In the liver paper the Methods and figure caption specify different statistical tests. [multcomp commands](../multcomp.md) · [Paper comparisons and warnings](multcomp/STUDIES.md)

VCFtools now computes overlapping-window FST and nucleotide diversity in Java, alongside per-site FST, named-pair LD and four original-tool adapters. Eleven papers used VCFtools. The measured human reference panels distinguish within-study validation from comparisons across differently selected marker sets. [Commands](../vcftools.md) · [Study crosswalk](vcftools/PUBLIC-STUDY-USES.md) · [Window definitions and limits](vcftools/WINDOWS.md)

## Priorities for new integrations

The preceding full-text screen covered 311 candidate labels. The [26 December checklist](#skipped-analyses-for-26-december-2026) lists the open items. MaxQuant appears in four studies. Each other open item occurs in one. The table lists additional opportunities for validation. Paper counts exclude ordinary word matches and unrelated software with the same name.

| Tool | Papers | Operation to qualify |
| --- | ---: | --- |
| Bakta | 1 | [Five RNA report totals](bakta-counts.md) are checked. Original bacterial annotation with database 5.0 and the study definition of unique tRNA counts remain unverified. |
| RAPIDS and cuML | 1 each | [OpenCL searches](gpu-atlas.md) matched the mapping and cosine graph checks. UMAP and Leiden used CPU. Testing original RAPIDS requires a separate compatible runtime. [R020](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) |
| Flagger | 1 | Extend [histogram fitting](flagger.md) to coverage-based assembly classification on P235 human assembly inputs. [P235](https://pubmed.ncbi.nlm.nih.gov/38991590/) |
