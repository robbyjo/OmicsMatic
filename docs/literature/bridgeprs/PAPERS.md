# P076 · BridgePRS

Hoggart and colleagues fitted polygenic predictors of quantitative traits using genome-wide association summary statistics and population-specific linkage disequilibrium. They benchmarked BridgePRS, PRS-CSx, PRS-CS-mult and PRSice-meta in UK Biobank (UKB) and the independent BioMe cohort. This study record covers the published performance results and scoring with every publicly deposited BridgePRS model. [Nature Genetics paper](https://doi.org/10.1038/s41588-023-01583-9) · [Open article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786716/) · [Pinned study repository](https://github.com/clivehoggart/BridgePRS_data/tree/a21b660fe64cbc6d12a92cf460dee34efd2fb8bf)

## Recovered performance results

We recovered 308 plotted phenotype-specific estimates of variance explained (R²) from the markers in Figure 4 and Extended Data Figure 5. We calibrated each panel with its own numeric axis. The median of the recovered points agreed with an independently measured Figure 3 boxplot median in all 24 cohort, population and method combinations. The largest absolute difference was 0.0000221 R². The figures have finite plotting precision. [All recovered points and sample sizes](STUDY-FIGURE-POINTS.tsv) · [Group means and medians](STUDY-FIGURES.json)

| Validation cohort | Population label in study | Traits | Individuals per trait |
|---|---|---:|---:|
| UKB | African ancestry | 19 | 756–1,214 |
| UKB | South Asian ancestry | 19 | 1,044–1,665 |
| UKB | East Asian ancestry | 13 | 1,034–1,235 |
| BioMe | African ancestry | 9 | 1,998–4,084 |
| BioMe | South Asian ancestry | 9 | 217–560 |
| BioMe | East Asian ancestry | 8 | 220–595 |

**The reported 61% improvement depends on which average is used.** Across the nine BioMe traits in people of African ancestry, the recovered mean R² was 0.04364 for BridgePRS and 0.02724 for PRS-CSx, a 60.18% relative increase. The medians were 0.04072 and 0.02483, a 64.01% relative increase. Measuring Figure 3 median lines directly gave 64.01%. The paper's abstract describes an average and the main text describes a median. Its printed BioMe values of 0.044 and 0.027 agree with the recovered means. In UKB, the recovered African-ancestry medians of 0.03077 and 0.02497 agree with the paper's 0.031 and 0.025. [Figures 3 and 4 and Extended Data Figure 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786716/) · [Numeric comparisons](STUDY-FIGURES.json)

Supplementary Table 1 also reports the within-UKB comparison of ranking loci by F statistic or by P value. In the order imputed F, imputed P, genotyped F, genotyped P, the mean R² values were 0.0413, 0.0403, 0.0413 and 0.0359 for African ancestry and 0.0683, 0.0688, 0.0694 and 0.0646 for South Asian ancestry. The verifier checks all eight printed numbers against the original supplement. [Supplementary information](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786716.1/41588_2023_1583_MOESM1_ESM.pdf)

**Skipped — individual-level phenotype validation.** The authors combined chromosome scores and compared covariate-only and covariate-plus-score regressions. Their BioMe R code computes incremental variance explained as `1 - (1 - adjusted_R2_full) / (1 - adjusted_R2_covariates)`. BioMe models used age, sex and 32 principal components. UKB models used age, sex, 40 principal components, assessment center and batch, plus fasting and dilution for biochemical traits. The public deposit lacks the linked original cohort genotypes, phenotypes, covariates and bootstrap draws. An authorized matched cohort and study splits would be needed to repeat these fits, intervals and the reported BioMe P value of 0.00006. [BioMe regression code](https://github.com/clivehoggart/BridgePRS_data/blob/a21b660fe64cbc6d12a92cf460dee34efd2fb8bf/biome_scripts/biome_var_explained.R) · [Published methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786716/)

## Deposited models and independent scoring

The deposit contains 51 named model files with 24,774,924 finite nonzero weights. Each file has one row per distinct variant ID and columns `snp effect.allele ref.allele effect`. There are 19 African-, 19 South Asian- and 13 East Asian-target files. The authors' repository README lists nine East Asian traits. The 13 released files and the paper's 13 UKB East Asian traits agree. BioMe measured eight of these. **The releases labelled `AFR_Eos_count` and `AFR_IGDF-1` are byte-identical**, including all 333,743 rows. We retained both original labels. Users comparing these two scores should verify their intended weights with the deposit authors. [Per-model inventory](STUDY-MODELS.json) · [Pinned model deposit](https://github.com/clivehoggart/BridgePRS_data/tree/a21b660fe64cbc6d12a92cf460dee34efd2fb8bf/models)

The chromosome 22 comparison uses 2,504 public 1000 Genomes Phase 3 participants from 26 population groups. We scored every model on the same panel to test arithmetic across the public weight files. The comparison examines allele and score handling. Measuring predictive accuracy requires matched phenotypes and genome-wide coverage. [Phase 3 project](https://www.internationalgenome.org/data-portal/data-collection/phase-3) · [Pinned reference inventory](STUDY-REFERENCES.json)

- The v5a chromosome 22 VCF contained 1,103,547 records and 1,096,356 unique biallelic IDs eligible for matching. Exact IDs intersected weights at 48,247 loci. At 48,242 loci at least one model had the complete matching allele pair. Across the 51 models that yielded 346,779 model–variant matches, including 70,719 with the VCF reference as the effect allele and 276,060 with the alternate allele as the effect allele. Individual models matched 3,781–12,428 weights. [Model coverage and discordances](STUDY-MODELS.json)
- The authors' PLINK 2 script scores by ID and named effect allele. The deposited four-column format places ID in column 1, effect allele in column 2 and weight in column 4. We also required both source alleles to match the VCF in a second, strict analysis. All 20 model rows with a discordant allele pair also had an incompatible effect allele. PLINK 2 selected exactly the expected marker IDs and returned byte-identical per-person score files from both inputs for each of the 51 models. [Original scoring script](https://github.com/clivehoggart/BridgePRS_data/blob/a21b660fe64cbc6d12a92cf460dee34efd2fb8bf/biome_scripts/plink_score.sh) · [PLINK 2 comparisons](STUDY-SCORES.json)
- An independent calculation read allele calls directly from the original phased VCF, counted each named allele and summed its dosage times the deposited weight. There were 120,797,968 observed matched genotype calls, all phased and none missing. The generated FAM marks every participant as a founder. Consequently each participant's `ALLELE_CT` and `DENOM` both equal twice the number of used markers. The authors' chromosome contribution, `SCORE1_AVG × ALLELE_CT`, equals the raw weighted sum up to arithmetic or display rounding on this panel. The largest absolute difference between the independent sum and PLINK 2's printed sum was 0.0000261, within PLINK's six-significant-digit precision. The largest difference for the contribution reconstructed from its printed average was 0.0000109. [Independent and PLINK comparisons](STUDY-SCORES.json)
- The packaged Java command scored both sets of inputs and returned 127,704 unique model–person rows per run. Sample keys and every numeric value in all six fields matched the direct VCF calculation exactly at binary64 precision. Both Java score tables had SHA-256 `98283ca8fb0aaecbd71fb9a808c0254e48adb18f5d3019620d4f8159c4201b6a`. The independent participant-level output is retained privately on the authorized Linux host. [Packaged command record](STUDY-PACKAGED.json)

## Reproduction

Use Python 3.11 or newer, NumPy 2.2.6, PyMuPDF 1.26.5, bcftools 1.19, PLINK v2.00a6 (23 November 2023), and the packaged Java CLI. Use a fresh work directory and retain the generated sample-level outputs in an authorized analysis location. The reference inventory includes versioned source URLs, GCS generations, byte sizes, CRC32C values, SHA-256 digests and per-object restore commands for 64 objects totaling 1,113,322,934 bytes. Restore each object at its `name` relative to `refs/` and verify its SHA-256 before running. [Immutable restores and checksums](STUDY-REFERENCES.json)

```sh
study=/path/to/OmicsMatic/tools/literature/bridgeprs
python3 "$study/study_figures.py" --refs refs --table figure-point-estimates.tsv --out figures.json
python3 "$study/study_models.py" --refs refs --work scores --out models.json
python3 "$study/study_scores.py" --refs refs --work scores --oracle partial-scores.tsv.gz --out scores.json
python3 "$study/study_packaged.py" --work scores --jar /path/to/omicsmatic.jar --oracle partial-scores.tsv.gz --inventory models.json --out packaged.json
```
