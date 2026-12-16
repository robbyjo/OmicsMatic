# PHM cell-type enrichment for human GWAS

Use `phm` to test whether gene expression in a particular cell type predicts stronger GWAS signals near transcription start sites (TSSs). The model adjusts for expression across cell types. [The skeletal atlas](https://doi.org/10.1038/s41586-024-08189-z) (R021) and [the osteoarthritis study](https://doi.org/10.1038/s41586-025-08771-z) (R035) link [Kumasaka's PHM](https://github.com/natsuhiko/PHM). Their analysis uses the **feature-level** model. Run upstream `hm` or its `fgwas_hm` launcher. The separate upstream `phm` executable models pairs of peaks.

**Before interpreting estimates** check convergence, variant coverage, genome build, allele order, expression scaling and the GWAS standard-error conversion. Read `WARNINGS.md` and `analysis-status.json`. SKIP3 means an input or runtime is missing. Supply it if permitted or leave that analysis skipped. FAIL2 calls for inspecting the model or input error and rerunning in a fresh directory. Exclude any unconverged estimate. A truncated panel can produce a valid data transformation and a failed fit.

## Prepare statistics, expression and LD

These commands use Java 17 or newer. Use paths to the packaged JAR and new output directories. The example assumes GRCh37 for all coordinates. Perform any coordinate conversion and check allele correspondence before joining. An import flag describes the build and does not lift positions.

```sh
java -jar omicsmatic.jar phm prepare-gwas --input portal.tsv.gz --format go2025 --build GRCh37 --se-method upstream-ci --sort true --invalid skip --out gwas
java -jar omicsmatic.jar phm prepare-expression --matrix expression.mtx.gz --genes genes.tsv --cells cells.tsv --tss tss-input.tsv --units log-normalized --out expression
java -jar omicsmatic.jar phm ld-scores --dosages reference.tsv.gz --tss expression/tss.tsv --window 500000 --out ld
java -jar omicsmatic.jar phm prepare-associations --gwas gwas/gwas.tsv --tss expression/tss.tsv --ld ld/ld.tsv --window 500000 --out evidence
```

- `prepare-gwas` preserves the declared effect allele. The R035 portal format uses `CHR POS CPTID EA NEA OR OR_U95`. The original converter uses `abs(log(OR_U95) - abs(log(OR))) / 1.96` for SE. This can change protective effects substantially. With both interval limits the explicit `ci-width` method uses (log(OR_U95) − log(OR_L95)) / 3.92. For `boer2021` supply `Chromosome Position SNPID EffectAllele AlternateAllele EffectSize.Beta Pvalue`. For `canonical` use `chrom pos variant beta se other_allele effect_allele`. Inspect `rejected.tsv` when skipping invalid rows.
- `prepare-expression` reads gene-by-cell Matrix Market data, the first gene-list field as ID, and TSVs with `cell_id cell_type` and `feature chrom tss`. Supply `--barcodes` when cell order differs. The default detection threshold is 200 cells. For counts, set `--units counts` to normalize by library size and apply log1p. Zeros enter group means. The baseline weights groups equally.
- `ld-scores` expects sorted `chrom pos variant` and complete diploid dosage columns for at least three samples. Each regional contribution uses r² − (1 − r²)/(N − 2). Match the half-window for both commands. R035 used 500 kb on either side of each TSS. `prepare-associations` computes log Bayes factors and distance and LD offsets. For direct GWAS tables with `p` replacing `se`, use `--se-from-p true`.

## Estimate and summarize

```sh
java -jar omicsmatic.jar phm fit --associations evidence/associations.tsv --features expression/features.tsv --all true --out fits
java -jar omicsmatic.jar phm enrich-original --associations evidence/associations.tsv --features expression/features.tsv --cell-type Osteoblast --executable /path/to/fgwas_hm --out original
java -jar omicsmatic.jar phm summarize --input published.tsv --by trait --p-source reported --out adjusted
```

Use the exact expression column name for a single cell type. The feature TSV starts with `feature`, includes named cell-type columns and ends with `baseline`. Association rows contain `feature log_bf log_prior` and optional `variant`. Use natural logs, group rows by gene and keep variant IDs unique within a gene. Both fitters accept one binary SNP annotation via `--atac-column NAME` with a selected cell type.

**Singular information matrix.** The original [forest workflow](https://github.com/cellgeni/nf-fgwas/blob/1268dfe589912d3784d46e58bdb5335379ffbea0/bin/makeForest.R) can substitute log OR 0 and SE 1 when inversion fails. The adapter flags this fallback and retains the underlying coefficients. Treat such a row as uninformative and inspect the design before retrying.

**Overflow warning.** In a separate numerical test we changed just the first height log Bayes factor. At 710, the original program warned of overflow and wrote the same four output files as an explicit value of 500. A value of 600 retained a distinct likelihood log. Java rejected 710 with FAIL2 and identified the offending association. Check the natural-log units and recompute the problematic input before proceeding.

The RNA model normalizes variant prior weights within each gene. Their weighted mean Bayes factor supplies evidence to the gene-level logistic model. Genes without variants are excluded. Inspect `enrichment.tsv` for the effect and uncertainty. In Java inspect `fit.tsv`, `coefficients.tsv`, `information.tsv`, `features.tsv` and `variants.tsv` for the fitted model. `--all true` applies Benjamini–Hochberg correction across the supplied cell types. Keep complete testing families when adjusting published P values. A published effect and P alone cannot recover the original uncertainty matrix.

The example `published.tsv` requires `trait cell_type log_or p_value` as tab-separated headers. For `--p-source wald`, replace the P value with a positive `std_error`. The command uses two-sided Wald tests, 95% intervals and a strict default FDR threshold of 0.1. Use `--by trait,tissue` when the original analysis corrected each trait and tissue separately.

## Evidence and limitations

[Comparison results](PHM-RESULTS.json) · [Public inputs and source digests](PHM-REFERENCES.json)

| Check | Finding | Interpretation |
| --- | --- | --- |
| [R021 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578895.1/41586_2024_8189_MOESM8_ESM.xls) and [R035 Table 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC12119359.1/41586_2025_8771_MOESM3_ESM.xlsx) | All 240 and 150 FDR decisions matched. Plot presence matched 51 of 52 comparable locations in R021 and all 150 in R035. | The positive R021 knee-replacement estimate for ChondroPro1 had no detected marker. The source tables lack the complete original genome-wide fit inputs. Across matched hip, knee and joint replacement traits, pairwise Spearman correlations of the reported effects across 30 cell types ranged from 0.70 to 0.83. |
| [GWAS portal](https://hugeampkpncms.org/dataset_downloads/mskkp) and [published converter](https://github.com/cellgeni/nf-fgwas/blob/1268dfe589912d3784d46e58bdb5335379ffbea0/bin/check_summ_stat.py) | Across 5,000 R035 rows, 1,256 of 2,530 protective effects had SE ratios outside [0.5, 2] comparing upstream CI and conventional width. The Boer conversion retained 2,198 of 2,200 knee records. All 1,000 alpha-angle effects and reported SEs were retained. | Select and record the SE convention. A rounded summary can lack usable information. |
| R021 expression and Boer knee associations | The bounded chromosome 22 check matched 77 expression values from 12,095 cells, 536 LD scores to the original six-decimal precision, and all 519 log Bayes factors and offsets exactly. The count control used 512 cells and 33,949 genes. | The 50 kb half-window kept each region within the reference panel. All six cell types reached the 10,000-iteration limit in both fitters. **There is no reportable enrichment estimate for this regional check.** |
| [Pan-UKB height](https://pan.ukbb.broadinstitute.org/downloads/), GTEx v8 skeletal muscle and [ENCODE peaks](https://www.encodeproject.org/files/ENCFF666UUK/) | Direct and adapter fits used 10,997 feature–variant rows for 28 genes, including 291 overlaps with open chromatin. The maximum absolute Wald summary difference from R was below 1.43 × 10⁻¹⁴. | This bulk-tissue fit has a separate prior and does not use the study's LD model. |
| [FinnGen](https://doi.org/10.1038/s41586-022-05473-8) and [Human Protein Atlas v23](https://v23.proteinatlas.org/about/licence) | Ten converged fits compared 208,098 variant posterior rows against the original program. Two binary annotation controls failed to converge in both implementations. | The binary indicator here measures promoter proximity. It provides no direct accessibility measurement. |

The [endometrial atlas notebook](https://github.com/ventolab/HECA-Human-Endometrial-Cell-Atlas/blob/244c282c20c3efd53707e3eb9f58bbd1cbd56ad7/Endometriosis_fGWAS/Endometriosis_fGWAS4_plot_results_R.ipynb) supports a separate six-row interval check. Its original local submission wrapper is unavailable. This comparison cannot establish use of a particular PHM binary.

## Repeat the comparisons

The [checker](../../../tools/literature/trait_evidence/phm_check.py) expects Linux, Java on PATH, R with readxl, Python 3.11 or newer with NumPy, SciPy, pandas, h5py, pyliftover and PyMuPDF 1.26.5, and the `bcftools`, `tabix`, `bgzip` and shell utilities called by the [pinned workflow](https://github.com/cellgeni/nf-fgwas/tree/1268dfe589912d3784d46e58bdb5335379ffbea0). Use that image's original `/opt/PHM/bin/hm` and `/opt/getRsq/src/getRsq` with matching libraries. The [tested PHM revision](https://github.com/natsuhiko/PHM/blob/09f70244f02c56e457b16d930c9006fcd4e03629/src/hm.c) needs compatible BLAS/LAPACK and GSL CBLAS. The source manifest records image and binary hashes. The toolbox does not redistribute the executables. The tested getRsq launcher loads the image's HTSlib 1.20. Mixing it with a system HTSlib previously caused a crash. The tested image postdates R021. No executable version was established for either historical study.

Prepare a dedicated input folder containing the files in the [source manifest](PHM-REFERENCES.json). Use the given local names, in particular `R021-article.pdf`. Preserve the exact sampling and file formats. The height control uses the first decompressed header line and the tabix slice `22:35500001-36500000` of the original GRCh37 source. The separate reference VCF covers GRCh38 `chr22:30000001-31000000`. Include all samples and phased calls for the specified biallelic SNPs. Changing releases, server response metadata or compression may change file hashes. Verify input identity before treating a run as a replay.

```sh
python3 tools/literature/trait_evidence/phm_check.py --jar omicsmatic.jar --sha256 "$(sha256sum omicsmatic.jar | cut -d' ' -f1)" --inputs /path/to/inputs --hm /path/to/fgwas_hm --getrsq /path/to/getRsq --out checked
```

Use a new directory for each run. The checker verifies the two workflow shell script hashes before use and writes `result.json` only when all checks pass. The checks cover the missing-executable branch and numerical failures. Use `--design /path/to/design` to reuse an independently verified `phm_benchmark_inputs.py` design for the same sources on later runs. Keep raw participant and reference data in permitted locations.

We acknowledge the participants and investigators of FinnGen, the Human Protein Atlas ([Karlsson et al.](https://doi.org/10.1126/sciadv.abh2169)), the Genetics of Osteoarthritis Consortium, the skeletal atlas authors, 1000 Genomes, Pan-UK Biobank, GTEx and ENCODE. Follow each source's access, use and attribution conditions.
