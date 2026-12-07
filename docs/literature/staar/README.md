# STAAR rare-variant association

STAAR tests a group of rare variants for association with a trait and combines evidence across functional annotations and frequency weights. The P154 DeepRVAT study used STAAR 0.9.6 as a comparison method in UK Biobank. It passed each gene and mask to STAAR and retained the STAAR-O P value. [Nature Genetics paper](https://doi.org/10.1038/s41588-024-01919-z) · [Study code deposit](https://doi.org/10.5281/zenodo.12742896)

| Available input | Command | Result |
| --- | --- | --- |
| Genotypes, phenotype, covariates, variant sets and optional PHRED annotations or kinship | `staar original` | Fitted original R null model, original STAAR tests, component P values, eligible variants and per-set diagnostics |
| Minor-allele scores, their null covariance, MAF, MAC and optional PHRED annotations | `staar score-test` | Native Java SKAT, burden and ACAT-V tests under both beta weights, annotation weights and omnibus P values |
| Long component P-value table from either command | `staar combine-components` | STAAR-O, baseline ACAT-O and six within-family Cauchy combinations |
| Gene, mask, P value and allele-count results | `staar correct-masks` | Within-gene and per-trait adjusted P values, the multiplicity denominator and strict significance call |

For the P154 profile, the sum of input effect-allele dosages must reach 10, input masks may contain up to 10,000 variants, and the upstream rare MAF cutoff is strictly below 0.001. An eligible mask with a missing P value makes the source’s gene-level minimum missing. The released script calculates its genome-wide denominator from the nonmissing gene tests for each trait. To use the 19,388 genes stated in the paper, supply `--tested-genes 19388`. The correction output shows which denominator was used. [Native guide](NATIVE.md) · [Original runtime setup](ADAPTER.md)

The release-matched original and native calculations were compared on measured GEUVADIS expression and detection in 91 donors. Across 36 combinations of mask, cutoff, annotation and model, all 612 P values passed the comparison, as did 1,248 variant eligibility checks. The maximum absolute P-value difference was 2.87 × 10⁻¹⁰. The mixed-model calculation in this check used a known covariance projection. The independent original runtime tests also cover fitted pedigree models. [Native comparisons](NATIVE-COMPARISON.json) · [Original package comparisons](ORIGINAL.md) · [Local build and tests](BUILD.json)

**Data access and interpretation.** The study released its comparison code, figures and supplementary results. Refitting its participant-level genotypes and phenotypes requires approved UK Biobank access. The authors reported miscalibration in their STAAR comparisons for binary traits. Treat those study results with that limitation, particularly for low-prevalence outcomes. [Study evidence and public data](PAPERS.md)

**If a run skips or fails**, read the terminal and `WARNINGS.md`. Exit 3 identifies an unavailable input or original runtime. Restore the named file or install the requested original STAAR version, then set the R executable and library path. Exit 2 identifies an invalid input, failed model or numerical problem. Correct the named issue and rerun with a new output directory. In a multi-set analysis, check every set’s status and reason before interpreting the P values.
