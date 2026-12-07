# STAAR gene and variant-mask association tests

`staar original` fits a quantitative or binary null model and calls the original R package on each requested gene and variant mask. It saves the original models, all annotation-weighted component tests, and the STAAR-O and ACAT-O probabilities. P154 compared annotation-weighted rare-variant tests in UK Biobank using STAAR 0.9.6. [Study](https://doi.org/10.1038/s41588-024-01919-z) · [Archived analysis code](https://doi.org/10.5281/zenodo.12742896) · [Software release](https://github.com/li-lab-genetics/STAAR/tree/2f67fafec591a45e81a54eca24564b09ce90e252)

## Run an analysis

```sh
java -jar omicsmatic.jar staar original \
  --genotypes dosages.tsv --samples samples.tsv --sets memberships.tsv \
  --annotations phred.tsv --trait phenotype --covariates age,sex,PC1,PC2 \
  --profile p154 --release 0.9.6 --r-library /path/to/R/library \
  --out results/new-run
```

Use a fresh output directory. All tables are tab-separated with a header. Sample IDs and variant IDs are text, including numeric-looking IDs. The runner aligns by key and retains variant order within each gene and mask.

| Option | File layout or setting |
| --- | --- |
| `--samples` | First column `sample_id`, one row per person. Supply a numeric phenotype and any requested covariates. Binary phenotypes use 0 and 1. Numeric covariates enter as continuous measurements and text covariates enter as factors. |
| `--genotypes` | First column `sample_id`, then one named column per variant. Each value is an allele dosage in [0, 2]. Supply the same people as the sample table. |
| `--sets` | Columns `gene`, `mask`, `variant_id`, one row per membership. Each variant must exist in the genotype table. A variant can belong to several different masks. |
| `--annotations` | Optional. First column `variant_id`, then one or more nonnegative, finite PHRED-scale annotation columns. Supply every variant used by a mask. Without this table, each component uses its original baseline weights. |
| `--kinship` | Optional under `standard`. A symmetric square table starting with `sample_id`, with positive diagonal and all sample IDs on both axes. This invokes the original GMMAT-backed mixed null model. |
| `--family`, `--trait` | `auto` selects binomial for two distinct phenotype values and Gaussian otherwise. Select either explicitly with `binomial` or `gaussian`. The default phenotype column is `phenotype`. |

The R environment needs STAAR and its dependencies, including Matrix and GMMAT for the relatedness model. Supply an existing library with `--r-library`, use `R_LIBS_USER`, or install the version under `~/.local/opt/omicsmatic/staar/VERSION/library`. Use `--rscript` to select Rscript and `--release` to check the loaded package version. See the recorded source and build settings for STAAR 0.9.6 on a modern R toolchain. [Upstream installation](https://github.com/li-lab-genetics/STAAR) · [Runtime qualification](ORIGINAL.md)

## Profiles and filters

The standard profile defaults to a strict MAF cutoff of 0.01 and requires at least two variants with 0 < MAF < cutoff. The P154 profile defaults to release 0.9.6 and cutoff 0.001. It skips raw masks exceeding 10,000 variants or with an effect allele count (EAC) below 10. EAC is the dosage sum across all variants in the input mask, before flipping or filtering. The original cumulative minor allele count (`cMAC`) applies to variants retained in the statistical test. The command records overrides from `--rare-maf` and `--min-variants` in `model.txt`. Use the original defaults for comparisons to P154.

P154 used five predefined coding masks and genome-wide ranked PHRED scores. Supply those memberships, the study-selected annotations and the phenotype-specific covariates to reproduce that analysis on accessible participant data. The paper’s leading constant covariate is removed under the P154 profile and is reported in the warnings. P154 requires called genotypes so its prefilter dosage sum is defined. The standard profile passes missing calls to the package’s major-allele imputation and records the number supplied. Inspect the warning for an imbalanced binary trait before drawing conclusions. [Study methods](PAPERS.md)

## Read the results

| File | Contents |
| --- | --- |
| `set-tests.tsv` | One row per requested gene and mask. `pval` is STAAR-O, `ACAT_O` is ACAT-O, and `num_variant` and `cMAC` come from the original model. `EAC` describes the input mask. Check `status` and `reason` for each row. |
| `components.tsv` | Every retained SKAT, Burden and ACAT-V test at beta weights (1,25) and (1,1). Each row identifies its gene, mask, method, weighting, annotation, role, original source label and p-value. |
| `eligible-variants.tsv` | Original-order variants for each requested mask, observed per-variant MAF, and the eligibility flag. |
| `original/null.rds`, `original/sets.rds` | Original R null fit and each successful gene/mask result. List positions follow the first appearance of each gene/mask pair in `--sets`. |
| `runtime-versions.txt`, `model.txt` | Actual release, R version, family, covariate model, sample count and rare-variant cutoffs. |

**Warnings and failures.** Read `analysis-status.json` and `WARNINGS.md` first. A mixed batch can complete with warnings and tested results for the eligible masks. Exit 3 signals missing inputs, an unavailable or mismatched runtime, or a batch with no eligible masks. Restore the named dependency or check the mask, EAC and MAF in `diagnostic-sets.tsv`. Exit 2 signals invalid keys or numeric input, a failed original fit, an exceeded time limit, or an occupied output directory. Review the specific error and `runtime.log`, correct the cause, and choose a fresh destination. Existing output is preserved on a retry. [Packaged diagnostics](ADAPTER-DIAGNOSTICS.json)

## Independent checks on human genotypes

The validation used measured LDLR expression from 445 GEUVADIS participants and a separate 2,504-person 1000 Genomes analysis of recorded sex as a population-adjusted negative control. The expression analysis tested two missense masks. The binary control tested missense, synonymous and PolyPhen-damaging missense masks with P154 eligibility. A prespecified positive-conservation score used 10 times the nonnegative part of hg19 100-way phyloP. These analyses used their own cohort definitions and annotations. P154's public aggregate results are evaluated separately. [Human comparisons](ADAPTER-HUMAN.json) · [P154 study results](PAPERS.md)

The two STAAR releases were checked against independent R calls on the same measured inputs. The 10 complete original set result objects, null coefficients, fitted values and residuals matched. The final printed comparisons include 180 component probabilities and 74 variant eligibility flags. In the binary control, the LDLR synonymous mask had EAC 711 before filtering and cMAC 8 across the six tested rare variants. [Scientific comparison](ADAPTER-HUMAN.json)

Restore the exact hg19 phyloP response using the generation in the public reference receipt. The receipt also identifies three verified original 1000 Genomes and VEP reference objects. The independent scientific inputs and model objects were privately archived and read back in full. [Reference restore information](ADAPTER-REFERENCES.json) · [Private preservation summary](ADAPTER-PRIVATE-RETENTION.json) · [Native methods](NATIVE.md)
