# Infer PRS-CS weights in Java

`prs-cs-tools --engine native` fits a single-population continuous-shrinkage model from GWAS summary statistics, target BIM alleles and supplied HDF5 linkage disequilibrium (LD) blocks. It runs entirely in Java. You can request posterior means, draws, average local shrinkage and a per-allele weight table.

**Before running, check the population and sample size.** Match LD ancestry to the discovery GWAS. Check genome build, variant identity, the definition of sample size and discovery–target overlap. A single declared N is used across all variants. Labels in a recipe cannot establish these properties. The fit estimates weights. It does not establish predictive performance or absolute risk.

## Try the checked example

From the project root, use a new output directory with the [two-chromosome synthetic recipe](../../examples/prs-cs-tools/current-beta-se-auto-both.json).

```sh
java -jar build/cli/omicsmatic-0.4.1.jar prs-cs-tools --engine native --options-file examples/prs-cs-tools/current-beta-se-auto-both.json --out demo-prs-cs
```

You should see 20 markers, four draws per marker, posterior means, local shrinkage and per-allele score weights. The 40-iteration example tests software behavior. Choose and assess a study-specific schedule independently.

The default engine remains `original`. It requires a sealed Python environment supplied through `--home` or `JLINALG_PRSCS_HOME`. Neither engine installs packages or downloads reference data during analysis. Native mode ignores the environment variable and rejects an explicit `--home`. There is no automatic engine change.

## Prepare study inputs

Copy a [recipe](../../examples/prs-cs-tools/README.md) and edit its string values. Paths are resolved from the working directory. Direct flags override the JSON settings.

| Input | What to supply |
| --- | --- |
| `summary` | Plain or gzip GWAS table. Supply SNP, A1, A2, then BETA or OR, then SE or P. For OR use SE of log OR. The effect refers to A1. Choose the matching `format`. |
| `target-bim` | Six-column PLINK BIM or gzip BIM. The first BIM allele is the output effect allele. |
| `reference` | A directory containing the lowercase family name `1kg` or `ukbb`, matching `reference-kind`. Supply `snpinfo_1kg_hm3` and `ldblk_1kg_chr1.hdf5`, etc., or the corresponding UKBB names. |
| `chromosomes` | Unique comma-separated autosome numbers, for example `1,22`. List all 22 explicitly for a full autosomal run. Output follows that order. |
| `sample-size` | Positive integer GWAS N. Declare `total` or `effective`. Quantitative traits require total N. For binary traits decide how to account for case-control balance before fitting. |
| Policies | Set unmatched, palindromic, strand, position and P-value policies explicitly. Review all excluded records and direction changes in the ledgers. Confirm any use of the upstream P floor of 1e-323. |

The reference table starts with CHR, SNP, BP, A1, A2 and MAF or AF. Use numbered HDF5 groups `blk_1`, `blk_2` and so on, each with `snplist` and square `ldblk` datasets. Selected SNPs must occur in reference-table order. The reader checks the source hashes and sizes, identifiers, matrix dimensions, selected correlations, symmetry and unit diagonal. Unselected blocks contribute to input limits. Missing selected SNPs, duplicate IDs and invalid matrices fail the fit.

The [original PRS-CS project](https://github.com/getian107/PRScs/tree/fbc9ec017652f0b40a6ab47f63747d97fa7d033b) documents input conventions and available LD panels. Use one population per run. PRS-CSx and combination of scores across populations are separate analyses.

## Choose the model

- `source-fbc9ec0` supports beta or OR with SE or P and `--posterior mean|draws|both`. Set `--write-psi true` for mean local shrinkage.
- Historical profiles require `--legacy-use offline-reproduction`. Profile `1.1.0` supports means and optional local shrinkage. Profile `1.0.0` supports P-based means only. These restrictions apply to both engines. Historical Python environments are for controlled offline use.
- Set `--phi auto` to learn global shrinkage separately on each chromosome, or supply a fixed positive value. Set positive `--a` and `--b`. Use a separate output directory for each alternative. Choosing among fixed values requires independent validation.
- Provide integer iterations, burn-in, thinning and an unsigned 32-bit seed. The difference between iterations and burn-in must be a positive multiple of thinning. Retain post-burn-in iterations divisible by thinning. The random seed restarts for every chromosome. The native engine uses one thread and one chain for both mean and draw output.

For aligned LD R, the [reference parser](https://github.com/getian107/PRScs/blob/fbc9ec017652f0b40a6ab47f63747d97fa7d033b/parse_genet.py) computes (R + V diag(s) Vᵀ)/2 using singular values s and right singular vectors V, without subsequent diagonal normalization. The Java implementation applies the same operation, then uses upper Cholesky factors and triangular solves for block effects. Each iteration updates residual variance, gamma auxiliaries, local shrinkage and optionally global shrinkage. The [sampler](https://github.com/getian107/PRScs/blob/fbc9ec017652f0b40a6ab47f63747d97fa7d033b/mcmc_gtb.py) and [generalized inverse Gaussian generator](https://github.com/getian107/PRScs/blob/fbc9ec017652f0b40a6ab47f63747d97fa7d033b/gigrnd.py) determine the order of the draws. The random stream matches the tested [NumPy RandomState conventions](https://github.com/numpy/numpy/blob/v1.26.4/numpy/random/src/legacy/legacy-distributions.c).

## Inspect the output

**Read `WARNINGS.md` and `analysis-status.json` first.** Use canonical tables only after a successful run. Keep `session.yaml` for the exact settings, chromosome-level summaries, source hashes and output hashes. Inspect `variant-ledger.tsv`, the three input ledgers, `native-marginals.tsv` and `ld-validation.tsv` for the actual model population.

| File | How to use it |
| --- | --- |
| `posterior-means.tsv` | One posterior mean per retained marker, with alleles, reference effect-allele frequency and units. |
| `posterior-draws.tsv` | One column per retained draw. Use separate seeds to assess sampling variability. |
| `shrinkage.tsv` | Posterior mean local shrinkage for each retained variant. |
| `score-weights.tsv` | Request `--score-export per-allele` with means or both. Standardized means are divided by √(2p(1−p)) using the aligned reference frequency. Check missing-genotype handling before [scoring](plink-score.md). |

The native output keeps double precision. The original exports seven significant digits. Floating-point differences in factorization and rejection sampling can change a chain. Review stability across seeds and compare with the relevant original edition before interpreting study-specific weights.

### Warnings and recovery

- **Exit 3 means skipped.** Restore the exact missing input or authorized original runtime. If installation is forbidden, leave that dependent analysis skipped. Native fitting still requires the reference panel.
- **Exit 2 means failed.** Check the reported format, policy, storage, timeout or numerical cause. Preserve diagnostics. Files in `partial/` are incomplete. Rerun into a new directory after fixing the cause.
- **Check capacity before a genome-wide fit.** Review `--maximum-model-variants`, `--maximum-input-rows`, `--maximum-ld-cells`, `--maximum-block-snps`, `--maximum-blocks`, `--maximum-retained-mib`, `--maximum-report-mib`, `--maximum-line-bytes` and `--maximum-posterior-cells`. Limits include full source blocks and data outside the final intersection. Default limits may require one chromosome per run, using the same seed. Full dense factorization cost grows cubically with block size. The retained-memory estimate cannot guarantee sufficient Java heap. Native timeouts are checked between numerical operations.

## Study settings that affect reproduction

| Paper | Reported choice |
| --- | --- |
| [P074](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807872/) | a = 1 and b = 0.5. Test phi of 0.000001, 0.0001, 0.01 and 1 in separate runs and select using independent data. |
| [P114](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649597/) | Fixed phi of 0.01 with East Asian 1000 Genomes LD. |
| [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) | Fixed phi of 0.01 and European 1000 Genomes LD, with effective N for binary outcomes. |
| [P088](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631763.1/PMC11631763.1.xml) | Automatic shrinkage and a European UK Biobank reference. Confirm the November 2022 revision before comparing to study weights. |
| [R040 supplement, page 40](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=40) | Automatic shrinkage for additive and interaction scores. Keep discovery estimates and downstream validation separate. |
| [R048](https://pmc-oa-opendata.s3.amazonaws.com/PMC11179256.1/PMC11179256.1.xml) | Automatic shrinkage with expanded reference blocks and separate preprocessing choices. |

The [comparison record](prs-cs-native/RESULTS.json) links all 16 papers and 17 uses. Some date labels and version names cannot be equated to a pinned source revision without additional evidence.

[Algorithm references and third-party notices](prs-cs-native/ATTRIBUTION.md)

## Validation

The [checker](../../tools/literature/prs_cs_native/compare.py) tests 56 archived original runs across three profiles. It also generates 22-autosome synthetic data in UKBB file layout and runs paired mean and draw exports for automatic shrinkage and the four fixed P074 settings. The [empirical check](../../tools/literature/prs_cs_native/empirical.py) uses [author inputs](https://github.com/getian107/PRScs/tree/fbc9ec017652f0b40a6ab47f63747d97fa7d033b/test_data) with N = 200,000 and phi = 0.01, and correlations from the [503-person European benchmark](gsa-mixer/ORIGINAL.md). We grouped 997 matching chromosome 22 markers into 16 consecutive blocks of at most 64 markers. Three absent markers are listed in the report. This block definition is for the comparison. No published cohort analysis or original LD release was reproduced.

Both engines use the same inputs in each comparison. Marker order and alleles must match exactly. The absolute effect or local shrinkage difference must be at most 1e-12 plus 1e-6 times the magnitude of the printed upstream value. Posterior mean weights are checked in per-allele units. The tests assess numerical agreement only.

For an independent rerun use the pinned Python environment and unmodified source from the [project installer](../../tools/literature/install_prscs.py). Keep test directories new, supply `test.bim` and `sumstats_se.txt` under `author-data`, and use the merged `g1000_eur_hm3_chr21to22` PLINK prefix. The scripts check input hashes.

```sh
python tools/literature/prs_cs_native/compare.py --home PRSCS_HOME --controls controls
python tools/literature/prs_cs_native/compare.py --controls controls --jar build/cli/omicsmatic-0.4.1.jar --out archived-and-synthetic
python tools/literature/prs_cs_native/empirical.py --home PRSCS_HOME --data author-data --panel data/g1000_eur_hm3_chr21to22 --out empirical --jar build/cli/omicsmatic-0.4.1.jar
```
