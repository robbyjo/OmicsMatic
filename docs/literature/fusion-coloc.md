# FUSION tissue models and classical COLOC

Run a transcriptome-wide association study (TWAS) and test for a shared association signal between the expression model and the GWAS. The Java command takes prealigned local panels and computes the association, applies the FUSION P value rule, and runs the classical single-causal-variant COLOC calculation. One manifest can cover multiple tissues and genes. [FUSION source](https://github.com/gusevlab/fusion_twas/blob/9346c1222bffbb34499fa7a8e23c1b701b55cb05/FUSION.assoc_test.R) · [coloc 5.2.3](https://github.com/chr1swallace/coloc/blob/v5.2.3/R/claudia.R)

**Before interpreting PP4**, verify the genome build, effect alleles, LD reference, eQTL panel size, GWAS scale and model choice. The program assumes those decisions are resolved in prepared data. The association threshold and the subsequent posterior criterion are separate decisions. A high PP4 alone does not establish a causal gene.

## Run with aligned data in Java

Save the following tab-separated files together. This two-SNP example illustrates the format using synthetic numbers.

`models.tsv`

```tsv
PANEL	ID	MODEL	N	variants	ld
example	gene1	enet	300	v.tsv	ld.tsv
```

`v.tsv`

```tsv
SNP	BP	Z	WEIGHT	top1
s1	100	4	0.12	0.21
s2	200	1	0.06	-0.12
```

`ld.tsv`

```tsv
SNP	s1	s2
s1	1	0.4
s2	0.4	1
```

```sh
java -jar omicsmatic.jar fusion-tools coloc --models models.tsv \
  --coloc-p 0.05 --gwas-n 15000 --out example-fit
```

* Each `PANEL` and `ID` pair must be unique. Relative paths resolve beside the model list. Use a new output directory. A locus contains 1 to 4,096 unique SNPs in weight-file order. Both axes of the reference correlation matrix must exactly match the ordered SNP IDs. The analysis reads one locus at a time.
* `WEIGHT` is the selected predictor coefficient for **standardized genotypes**. `top1` is the separate original top1 column, on the FUSION eQTL Z scale. Include all matched SNPs, even with zero weights. Missing weights become zero with a warning. For a model name starting with `top1`, only the first largest absolute selected coefficient is retained. For the exact model name `top1`, the two columns must agree and COLOC uses that same sparse vector.
* The model's `N` gives the eQTL sample size. If the entire column is absent, provide `--panel-n sizes.tsv` with unique `PANEL` and `N`. An unavailable value can use a file-specific `N.tot` column. Zero or negative N does not trigger this fallback. `--gwas-n` is a separate positive integer.
* `Z` always drives TWAS. For missing GWAS Z use `NA`. FUSION uses a 0.1 ridge when predicting a missing Z, and rescales by the prediction standard deviation. Default limits are `--max-impute 0.5` and `--min-r2pred 0.7`. The latter tests mean prediction R² among nonzero selected weights, including observed SNPs with R² equal to one.
* For COLOC, supply both `BETA` and `SE` in the variant file to use GWAS effect estimates and squared standard errors. The command rejects nonpositive SE. If either column is absent, provide `--gwas-n` and the command uses the completed Z vector divided by √N, with variance 1/N. When both columns exist, an NA effect or SE suppresses the entire model's COLOC output. Supplying GWAS N cannot override that outcome.

## Start from FUSION weights

The optional [preparation script](../../tools/literature/fusion_coloc/prepare.R) needs base R and the OmicsMatic source checkout. Use only trusted R workspaces. Keep the input weights, LD and derived per-variant outputs private according to their access conditions. Use the original PLINK reference prefix without the chromosome suffix. The example expects `reference.1.bed`, `.bim` and `.fam`.

```sh
Rscript --vanilla tools/literature/fusion_coloc/prepare.R \
  --sumstats study.sumstats --weights tissue.pos --weights_dir weights \
  --ref_ld_chr reference. --chr 1 --out prepared
java -jar omicsmatic.jar fusion-tools coloc --models prepared/models.tsv \
  --coloc-p 0.05 --gwas-n 10000 --out tissue-results
```

The converter uses the bundled FUSION reader with mean imputation and the original allele flags. It aligns by SNP identifier and flips Z, BETA and prediction weights where indicated. The flags allow some incompatible allele combinations. Check compatibility separately. Monomorphic loci, duplicate identifiers, invalid matrices and incompatible model labels require review. The converter selects the model with the lowest cross-validation P value or accepts `--force_model`. Supply `--PANELN` when the weights list lacks an N column. Each weight file is loaded in a fresh environment to prevent a previous gene's N.tot from leaking into the next one. The converter writes `models.tsv` only after all loci are prepared.

## Read the two outputs

`results.tsv` keeps all tested models in input order. It reports the N source, effect pathway, SNP and nonzero weight counts, missing Z count, imputation quality, TWAS Z and unrounded P. The strict rule `TWAS.P < --coloc-p` determines whether to run classical COLOC. In the archived threshold test, a displayed P of 0.0139 conceals the full value 0.01394797847715. That value exceeds the configured cutoff 0.01392398923857497, so the model has no posterior.

FUSION treats both traits as quantitative with standard deviation one, including for a disease GWAS. It converts eQTL Z to beta and variance using the eQTL size. Single-trait priors are 10⁻⁴ and the shared prior is 10⁻⁵. PP0 through PP4 represent no association, eQTL only, GWAS only, distinct variants and a shared variant. FUSION rounds these independently to three decimal places. They may not sum to one. `RAW.PP0` through `RAW.PP4` preserve the computed values. Document which columns you use for downstream thresholds.

`variants.tsv` reports original and completed GWAS Z, imputation R², effective weight and the two Z values used for COLOC. `SNP.PP.H4` gives the conditional probability of each variant **given a shared signal**. Its meaning differs from regional PP4.

**Warnings and recovery**

| Result | Action |
|---|---|
| `OK` | Inspect the model, sample sizes and posterior evidence. |
| `ABOVE_THRESHOLD` | The full-precision P is at or above the specified trigger. Leave PP fields missing. |
| `MISSING_EQTL_N` or `MISSING_GWAS_EFFECT` | Restore sample size or the complete effect table. A usable TWAS result can still exist. |
| Other model status | Review missingness, weight support, imputation quality or the LD matrix. Do not rank absent estimates as zeros. |
| Exit 3, `SKIP3` | Restore the unavailable input. Skip preparation if R cannot be installed. |
| Exit 2, `FAIL2` | Correct invalid data, flags, order or dimensions. Retry with a fresh output directory. |

Check `analysis-status.json` and `WARNINGS.md` when present. A successful batch can contain unavailable models. A failed Java batch publishes neither results table. Use [original FUSION](FUSION_WORKFLOWS.md) for R workflow replay, training, permutation, SuSiE or combined colocalization modes, and the original chromosome 6 MHC split. Prepared Java models do not infer locus exclusions or split the MHC.

## Paper context and verification

| Study | Reported use |
|---|---|
| [P120](https://doi.org/10.1038/s41588-025-02410-z) | Hypothyroidism, six GTEx v8 tissues, P below 2.97 × 10⁻⁶, PP4 above 0.75 within 1 Mb of the sentinel. |
| [P131](https://doi.org/10.1038/s41588-026-02735-3) | Second-order GWAS factors, prediction weights across 45 GTEx tissues and PP4 above 0.80 alongside T-SEM. |
| [R030](https://doi.org/10.1016/j.ajhg.2024.04.016) | Brain expression and BMI, MHC excluded, PP4 above 0.8 and a separate lead-variant LD criterion. |

The studies do not establish every original invocation flag. Their reporting criteria do not set the example's `--coloc-p`.

The [verification script](../../tools/literature/fusion_coloc/verify.py) reads the project's archived synthetic BED panels and R weights, verifies their hashes, and runs the original FUSION script and [independent R checks](../../tools/literature/fusion_coloc/reference.R). Use Python 3.11 or later, R with coloc 5.2.3, here and optparse, and the project JAR. Use a fresh working directory.

```sh
python tools/literature/fusion_coloc/verify.py --jar omicsmatic.jar --work new-check
```

Across 21 synthetic models, the Java results matched the original program’s 85 rounded posterior fields and retained 40 missing posterior fields. For 739 unrounded numeric comparisons the maximum absolute difference was 4.45 × 10⁻¹⁵ or less. These checks cover both GWAS effect paths, allele reversal, imputation, top1 selection, the P threshold and missing effects. The R 4.6.1 run reported packages built under R 4.6.2. The test uses synthetic fixtures and does not reproduce participant-level analyses. [Detailed numerical results](fusion-coloc/RESULTS.json)
