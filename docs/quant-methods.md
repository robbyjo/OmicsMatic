# Quantitative study workflows

The [catalog](literature/catalog-20261215/README.md) links each observation to its source. A tested command covers the indicated operation. Versions, eligibility criteria and participant data may still differ from the publication.

| Study | Task | Entry point |
| --- | --- | --- |
| [R010](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513840/) | Impute continuous biomarkers after quality control | [mice](#biomarker-imputation) |
| [R015](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/) | Compare the reported robust fit with the released MASS and sfsmisc analysis | [robust-eqtl](robust-eqtl.md) |
| [R018](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447112/) | Estimate site associations with dosage class and adjust families of tests | [Multinomial models](#site-associations) |
| [R039](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) | Fit latent growth, mediation and mixture models | [growth-models](growth-models.md) |
| [R040](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/) | Recover very small probabilities and optionally combine tests | [rmpfr](rmpfr.md) |

**Before using results** Read terminal messages and `WARNINGS.md`. **SKIP3** means restore a missing input or supply the specified runtime if installation is permitted. Otherwise skip the analysis. **FAIL2** means fix the reported input or model issue and retry in a new directory. Do not use partial results. Keep participant data, individual fitted probabilities, imputed matrices and licensed resources in an approved private environment.

## Site associations

```sh
java -jar omicsmatic.jar study-stats multinom --input subjects.tsv --adjust age,tmb,fga,male --out model
java -jar omicsmatic.jar study-stats multinom-adjust --input tests.tsv --across sites --out corrected
```

For one gene and tumor type at a time, supply one independent observation per row. Required columns are `id`, `site`, `group` and the numeric covariates named in `--adjust`. Each site and dosage group is a category. The control group defaults to `WT`. Pass `--control LABEL` to change it. The default reference site is the most frequent among controls. Resolve ties explicitly with `--reference SITE`. The caller selects the cohort, minimum carrier count and any transformations. Do not count several sites from one participant as independent records.

Java fits an unpenalized baseline-category multinomial logit with an intercept, group indicators and common design columns, allowing separate coefficients for each non-reference site. Damped Newton steps use the full information matrix. Estimates and their covariance return to original units after internal scaling. Empty group–site combinations, singular designs, unstable intervals and failed convergence stop the fit. The implementation supports at most 800 coefficients. It covers a numeric-design subset of [nnet multinom](https://stat.ethz.ch/R-manual/R-devel/library/nnet/html/multinom.html). It does not train general neural networks.

- `results.tsv` reports coefficients, standard errors, two-sided Wald P values, odds ratios and 95% intervals. `contrasts.tsv` uses the joint covariance for pairwise group differences. `fitted.tsv` gives each site's fitted probability for each ID.
- For adjustment, concatenate each group's raw tests with identifiers in `tumor`, `gene`, `site`, `group`, `p`. Include every tested row before filtering. Use a consistent reference category for cross-gene comparisons. Supply one row for each unique combination. The output includes family sizes.

**Choice of testing family matters.** The [article](https://doi.org/10.1038/s41588-026-02666-z) describes adjusting for genes within a tumor type. In its [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447112.1/41588_2026_2666_MOESM3_ESM.xlsx), Table 10 has 384 rows across eight tumor types. Benjamini–Hochberg adjustment over sites within tumor, gene and dosage (`--across sites`) matched all 1,148 available adjusted values within 1e-12. Adjustment over genes within tumor, site and dosage (`--across genes`) matched 323. This comparison establishes numerical agreement for the published table. The original scripts and participant-level fits remain unverified. Four dosage comparisons were missing. The 255 published raw zeros were retained as printed, with unknown underlying precision. For 1,146 usable log intervals the implied two-sided Wald probabilities agreed within 1e-6. Two intervals were unusable.

## Biomarker imputation

```sh
java -jar omicsmatic.jar study-stats mice --input markers.tsv --rscript /path/to/Rscript --imputations 5 --iterations 5 --donors 5 --seed 1998 --out imputed
```

Install [mice 3.20.0](https://cran.r-project.org/package=mice) in the selected R environment if permitted. Test availability with `Rscript --vanilla -e "packageVersion('mice')"`. Supply a unique `id` and at least two numeric columns. Mark missing cells `NA`. Exclude identifiers, categorical features and derived outcomes from the numeric predictor matrix. The [original sampler](https://amices.org/mice/reference/mice.html) uses predictive mean matching for each incomplete measurement and the other variables as predictors. The study specifies the package. The release, donor count, iterations and seed above are reproducible analysis choices. The authors' exact imputation settings are unavailable.

`results.tsv` maps diagnostic variables to their names and observed counts. Inspect `chains.tsv` and `runtime.log`. Dropped predictors or logged sampler events stop the analysis. Review chains and distributions to decide whether more iterations are needed. Each `complete-N.tsv` preserves participant IDs and observed values. Fit the planned model separately to each table and pool estimates and uncertainties across imputations.

## Reproduce the comparisons

Use Python 3.11 or later and an R library with mice 3.20.0 and nnet 7.3-20. Supply absolute file paths and a new scratch directory. The [verification script](../tools/literature/quant_methods/verify.py) checks the workbook digest, calls [independent R controls](../tools/literature/quant_methods/check.R), runs the packaged commands and checks both testing families.

```sh
python tools/literature/quant_methods/verify.py --workbook /data/41588_2026_2666_MOESM3_ESM.xlsx --java /path/to/java --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript --scratch /path/to/new-folder
```

On synthetic controls, 14 coefficients, their standard errors, probabilities, contrasts and all 1,440 fitted probabilities matched within 5e-8 absolute error. Relative error for the interval endpoints was below 2e-8. Across four imputations all 204 missing values matched direct R output and 2,996 observed values remained unchanged. [Comparison details](literature/quant-methods/COMPARISONS.json)

## Additional commands

These previously integrated commands now ship in the standalone source tree. Run each help command after the JAR filename. The tests exercise supported operations, error paths and input handling. Original vendor programs, cloud services and external databases require separate access. Publishing the code does not repeat those external runs.

| Tool and implementation | Papers | Help | Scope and checks |
| --- | --- | --- | --- |
| [DeepVariant](../src/main/java/org/jlinalg/cli/DeepVariantCli.java) | [R019](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649601/), [R032](https://pmc.ncbi.nlm.nih.gov/articles/PMC12987547/) | `deepvariant --help` | Use deepvariant call-original with the paper-specific binary, model and matching reference. Confirm WGS or WES for the short-read study and PACBIO gVCF output for the long-read study. GLnexus joint calling is separate. |
| [deMULTIplex2](../src/main/java/org/jlinalg/cli/Demultiplex2Cli.java) | [P153](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447104/) | `demultiplex2 --help` | Use demultiplex2 with cell-by-tag counts and the supported edition. Inspect negative, singlet and multiplet assignments. |
| [DropEst](../src/main/java/org/jlinalg/cli/DropEstOriginal.java) | [P015](https://pmc.ncbi.nlm.nih.gov/articles/PMC11735409/) | `dropest --help` | Use dropest with aligned inputs and the chosen annotation and barcode configuration. Check count definitions and matrix quality separately. |
| [gaston](../src/main/java/org/jlinalg/cli/GastonCli.java) | [P175](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504339/) | `gaston --help` | Use gaston for a QQ diagnostic of association P values. Verify exclusions, thinning and plotting positions against the intended study. |
| [geNorm](../src/main/java/org/jlinalg/cli/GeNormFamily.java) | [P040](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) | `genorm --help` | Use genorm rank-normqpcr with the correct quantity scale and reference candidates. Inspect reference stability before normalization. |
| [GeomxTools](../src/main/java/org/jlinalg/cli/GeomxCli.java) | [P040](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) | `geomxtools --help` | Use geomxtools q3 with the appropriate assay and retained regions. Verify normalization factors before fitting any patient contrast. |
| [GEPIA2](../src/main/java/org/jlinalg/cli/Gepia2Cli.java) | [P040](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) | `gepia2 --help` | Use gepia2 for expression correlation and comparison of exported summaries. Check the requested cohort, transformation and database release. |
| [hapCon](../src/main/java/org/jlinalg/cli/HapconCli.java) | [P071](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/) | `hapcon --help` | Use hapcon estimate with aligned marker observations and an independently established error estimate. Verify panel, chromosome and site selection. |
| [HAPGEN2](../src/main/java/org/jlinalg/cli/Hapgen2Original.java) | [P076](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786716/) | `hapgen2 --help` | Use hapgen2 for simulation with matched phased haplotypes, allele definitions, genetic map and explicitly declared risk loci. |
| [lcMLkin](../src/main/java/org/jlinalg/cli/LcmlkinOriginal.java) | [P071](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/) | `lcmlkin --help` | Use lcmlkin with genotype likelihoods on the declared scale. Check allele frequencies, coverage and relatedness assumptions before interpreting kinship. |
| [LDBlockShow](../src/main/java/org/jlinalg/cli/LdBlockShowOriginal.java) | [P235](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/) | `ldblockshow --help` | Use ldblockshow for a selected genomic interval with consistent sample and variant filters. Verify coordinate build and LD statistic. |
| [MACS iQ View](../src/main/java/org/jlinalg/cli/MacsiqViewCli.java) | [P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/), [R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) | `macsiqview --help` | Use macsiqview stitch or fuse for translation-based alignment and tile fusion, or measure for per-cell means from supplied masks. Original vendor registration and donut segmentation remain unreplayed. |
| [METASOFT](../src/main/java/org/jlinalg/cli/MetasoftCli.java) | [R035](https://pmc-oa-opendata.s3.amazonaws.com/PMC12119359.1/PMC12119359.1.xml) | `metasoft --help` | Use metasoft analyze with aligned effect and standard-error pairs per study and the appropriate Han–Eskin null table. Check allele direction and missing studies. |
| [MSMC](../src/main/java/org/jlinalg/cli/MsmcOriginal.java) | [P045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/), [P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/) | `msmc --help` | Use msmc with eligible multihetsep inputs. Interpret demographic curves only after applying the study mutation rate and generation time. |
| [msprime](../src/main/java/org/jlinalg/cli/MsprimeCli.java) | [P209](https://pmc.ncbi.nlm.nih.gov/articles/PMC12668784/) | `msprime --help` | Use msprime simulate-original with the pinned Python package and a specified demography, seed and sample scheme. Inspect simulated tree summaries. |
| [OncoScore](../src/main/java/org/jlinalg/cli/OncoScoreCli.java) | [P169](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525171/) | `oncoscore --help` | Use oncoscore on dated literature counts. Retain query definitions and background counts because scores change as literature accumulates. |
| [PESCA](../src/main/java/org/jlinalg/cli/PescaCli.java) | [P072](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/) | `pesca --help` | Use pesca with harmonized z scores and ancestry-matched signed LD. Check locus order and causal-prior estimates before interpreting shared and population-specific posterior probabilities. |
| [PopLDdecay](../src/main/java/org/jlinalg/cli/PopLdDecayCli.java) | [P109](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631756/), [P171](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447107/) | `poplddecay --help` | Use poplddecay stats with the correct population and distance limits. Keep PLINK-derived pairs separate from estimates calculated from VCF. |
| [scater](../src/main/java/org/jlinalg/cli/ScaterCli.java) | [P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) | `scater --help` | Use scater pca with matched features, cells and expression matrix. Check centering, scaling, feature selection and component signs. |
| [scikit-allel](../src/main/java/org/jlinalg/cli/ScikitAllelCli.java) | [P078](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786714/) | `scikit-allel --help` | Use scikit-allel for VCF conversion and slices of supported HDF5 fields. Verify sample order, dimensions, missing genotypes and field types. |
| [semopy](../src/main/java/org/jlinalg/cli/SemopyCli.java) | [P062](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668712/) | `semopy --help` | Use semopy paths for the numeric path model or the original semopy 2.3.11 workflow for supported model syntax. Check missing data policy and convergence. |
| [UCSC Xena](../src/main/java/org/jlinalg/cli/XenaCli.java) | [P040](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) | `xena --help` | Use xena with the intended hub, expression dataset and matching phenotype identifiers. Verify sample alignment and expression units. |
| [vcffilter](../src/main/java/org/jlinalg/cli/VcfFilterOriginal.java) | [P198](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568759/) | `vcffilter --help` | Use vcffilter with the stated quality, allele-frequency and read-support expressions. Check biallelic and SNP restrictions separately. |
| [VistoSeg](../src/main/java/org/jlinalg/cli/VistosegCli.java) | [P096](https://zenodo.org/api/records/13321265/files/Script_22.r/content#L8-L10) | `vistoseg --help` | Use vistoseg on calibrated tissue images. Check staining, segmentation, spot centers and mask overlap before comparing nuclei per spot. |
| [WGS-SNP heritability LD-score code](../src/main/java/org/jlinalg/cli/LdscWgsScores.java) | [R038](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/PMC12851931.1.xml) | `ldsc-tools --help` | Use ldsc-tools wgs-ld-scores for the supported score calculation. The complete assembly comparison and custom inverse-probability regression need separate checks. |

### Earlier forearm-fracture study

PASCAL shares a table reader with the association commands. Use `pascal --help` for gene and pathway scoring. The earlier fracture analysis used publicly available Reactome memberships. A match to the published total of 1,077 pathways does not establish identical membership. Keep the historical result separate from the current 250-paper count. Use your own permitted gene sets with the expected identifiers and genome build. The [numerical notices](../src/main/resources/org/jlinalg/pascal/THIRD-PARTY-NOTICES.txt) accompany the source.
