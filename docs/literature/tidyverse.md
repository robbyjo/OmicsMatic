# R018 cohort preparation with tidyverse semantics

[Calonaci and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447112/) report R 4.3.2 and tidyverse 2.0.0 under *Statistics and reproducibility*. Their [deposited scripts](https://zenodo.org/records/20038793) identify the actual readr and dplyr expressions. The Java commands below implement three bounded table operations from those scripts. They run without R, network access or study downloads.

## Prepare clinical and genomic inputs

```sh
java -jar omicsmatic.jar tidyverse prepare --cohort msk --patients patient.tsv --samples sample.tsv --mutations mutations.tsv --out msk-new
java -jar omicsmatic.jar tidyverse prepare --cohort dfci --patients patient.tsv --samples sample.tsv --mutations mutations.tsv --out dfci-new
```

Use tab-separated records with unique headers. The commands skip the four metadata lines before each clinical header, as in the deposit. For plain clinical headers add `--skip 0`. The mutation header is always first. Empty fields and literal `NA` indicate missing data. Supply stable text IDs with no surrounding whitespace.

| Input | Required columns |
| --- | --- |
| Patients | `PATIENT_ID` unique per row |
| Samples | Unique `SAMPLE_ID`, `PATIENT_ID`, `TUMOR_PURITY` as percent, plus `ONCOTREE_CODE` for MSK or `ONCOTREE_PRIMARY_DIAGNOSIS` for DFCI |
| Mutations | `Tumor_Sample_Barcode`, `Hugo_Symbol`, `Chromosome`, `Start_Position`, `End_Position`, `t_alt_count`, `t_ref_count`, `Reference_Allele`, `Tumor_Seq_Allele1`, plus `HGVSp_Short` for MSK or `Amino_Acid_Change` for DFCI |

Supply unprefixed chromosome labels, positive integer positions with end at least start, and nonnegative integral read counts whose sum fits a signed 32-bit integer. The script prepends `chr`, adds one to the end, copies **Tumor_Seq_Allele1** to `alt`, and calculates total depth and variant read fraction. Confirm that these conventions apply to your input. Additional fields pass through. Java preserves source text in untouched columns and rejects ambiguous headers, missing keys, duplicate clinical IDs, fractional counts and out-of-range percentages. It does not reproduce arbitrary readr type inference or general many-to-many joins.

| Rule | MSK | DFCI |
| --- | --- | --- |
| Specimen purity | Any nonmissing percent | Strictly above 10% |
| Mutations before counting | Keep all, including missing or zero depth | Require nonmissing, positive alternate count and depth |
| Sample eligibility | At least two retained rows and usable clinical data | Same |
| Source in [scripts.zip](https://zenodo.org/api/records/20038793/files/scripts.zip/content) | `scripts/1.1.prepare_msk_met.R` lines 9–116 and 125–126 | `scripts/1.2.prepare_dfci.R` lines 9–131 and 140–141 |

- **clinical.tsv** joins sample and patient data on `PATIENT_ID`, converts purity to a fraction, applies all nine tumor code groupings and keeps eligible samples in specimen order. Patient-only rows fail the purity filter. Unmatched specimens can qualify with missing patient fields. Shared extra clinical columns take suffixes `.x` for sample and `.y` for patient.
- **ok_samples.tsv** lists eligible sample IDs. Repeated mutation rows count separately.
- **genomic.tsv** retains the full prepared mutation table passed to the authors' initialization step, including samples absent from the eligible clinical group. Restrict by `ok_samples.tsv` if you need a matched-only table. Check MSK `NA` fractions for missing read counts and `NaN` fractions for zero depth.

## Prepare evaluation groups

These commands take **already classified** rows with columns `sample`, `tumor_type`, `gene`, `class`, and `genotype`. Classification and selection of the upstream analysis population are separate steps. The commands do not fit survival or logistic models.

```sh
java -jar omicsmatic.jar tidyverse survival --classified subset.tsv --gene G1:h --tumor-type OTHER --out survival-new
java -jar omicsmatic.jar tidyverse propensity --classified classified.tsv --out propensity-new
```

**survival** follows `prepare_input` in `scripts/4.survival_analysis.R` lines 94–119. Supply the same already subsetted tumor population, hotspot status and genotype grouping required for your comparison. The command accepts a literal gene base of letters, digits, underscores and hyphens. A colon may introduce a more specific label. Among exact matches it keeps the highest class per sample (PMK, BK, then PWK), breaking ties by first row. The wild-type branch independently chooses the first row per sample whose genotype lacks the base name as a substring. It relabels the gene and class, preserves other columns, and appends these records after the mutated rows in `survival.tsv`. Each branch is ordered by sample ID. Review missing genotypes and substring collisions such as G1 in G10. Resolve any samples reported in both branches before use.

**propensity** follows `scripts/6.metastatic_propensity.R` lines 10–77. Also supply `type` and nonnegative integral `MET_COUNT`. Only `Primary` rows with a tumor type contribute. LUAD labels split by KRAS and EGFR substring presence and BRCA labels lose ILC and IDC prefixes. Within each tumor and gene, `propensity.tsv` reports distinct sample counts per observed class and metastatic indicator (positive count versus zero). Missing outcomes or classes form separate strata. The command retains groups with `N >= 100`, where `N` sums counts over strata and `min.n` is the smallest observed stratum. A sample in two strata contributes twice to the total.

## Warnings and verification

**Read WARNINGS.md and analysis-status.json.** Review empty output groups, missing patient matches and incomplete outcomes. **SKIP3** means a required file is missing. Restore it and rerun. **FAIL2** means an invalid option, input or processing error. Check stderr, headers, skip count, IDs, units and the reported field, then retry with a new output directory. Failed analyses publish no data tables.

The [synthetic verifier](tidyverse/verify.py) uses standard-library Python and R with readr and dplyr. Save the original [scripts.zip](https://zenodo.org/api/records/20038793/files/scripts.zip/content) under the `--source` folder. The verifier checks its SHA-256 against `b90c546b173736afe7d8c558392736247e40ae83be44d9bfb9fc4ee43ab54056`. An optional private `Rlib` in that folder supplies the R packages.

```sh
python docs/literature/tidyverse/verify.py --java java --jar omicsmatic.jar --rscript Rscript --source source-folder --out comparison.json
```

The verifier runs the original R expressions above on synthetic inputs, evaluating the clinical argument of `init` separately. It checks headers, row order, matching, eight tables and two error paths. Text and discrete counts must agree exactly. Purity and allele fractions use an absolute tolerance of `1e-12`. Validation used R 4.6.1, readr 2.2.0 and dplyr 1.2.1. The Windows binaries reported being built under R 4.6.2. The paper reports the tidyverse metapackage version only. No INCOMMON inference, model fitting, original study measurements or historical environment replication is claimed.
