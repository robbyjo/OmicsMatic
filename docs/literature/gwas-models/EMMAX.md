# EMMAX kinship and quantitative association

Use Java for the deterministic March 2010 calculations. Choose a matching original executable if the historical release matters. The February 2012 estimator handles missing calls and monomorphic markers differently. [Method](https://doi.org/10.1038/ng.548) · [Michigan software and download conditions](https://csg.sph.umich.edu/kang/emmax/download/index)

## Prepare the data

Use PLINK transposed diploid `recode12` data with two allele codes per TFAM sample. Code missing calls as `0 0`. The native hardcall predictor counts allele 2. Keep the exact FID and IID order for phenotype and covariate records, with no headers. Include an intercept when providing covariates. Omit the covariate file to fit only an intercept. The analysis excludes missing phenotypes and mean-imputes missing predictors in retained samples.

```sh
java -jar omicsmatic.jar emmax kinship --tped panel.tped --tfam panel.tfam --method bn --missing mean --chromosomes autosomal --out kin
java -jar omicsmatic.jar emmax assoc --tped panel.tped --tfam panel.tfam --pheno trait.txt --covariates covariates.txt --kinship kin/kinship.tsv --out scan
```

The headerless square matrix in `kinship.tsv` follows `samples.tsv`. Check the number of retained markers. The autosomal filter uses numeric chromosome prefixes from 1 through 22. Choose `--chromosomes all` for other contig names when appropriate. Use `--method ibs` for identity by state or `--missing pairwise` for pairwise handling. A quantitative predictor file for `assoc --predictor-format quantitative` has four marker fields followed by one measurement per sample. A measured zero is valid.

**Do not rank singular results.** Read the run warnings and inspect matrix entries and sample order. Undefined kinships need adequate marker coverage. A singular marker can return a nonfinite effect and P = 1. Do not convert its effect to zero.

## Original Linux comparison

The project does not distribute Michigan's executables. Read the download page, including the authors' request for notification, before setup. If your environment does not permit the installation, leave the original analysis skipped. Select a fresh output directory for each step.

```sh
python3 tools/literature/emmax_original_setup.py --runtime /path/to/emmax
java -jar omicsmatic.jar emmax kin-original --runtime-version beta-07Mar2010 --executable /path/to/emmax/beta-07Mar2010/emmax-kin --input panel --method bn --digits 10 --out original-kin
java -jar omicsmatic.jar emmax assoc-original --runtime-version beta-07Mar2010 --executable /path/to/emmax/beta-07Mar2010/emmax --input panel --pheno trait.txt --kinship original-kin/kinship.kinf --covariates covariates.txt --digits 10 --out original-scan
python3 tools/literature/emmax_original_controls.py --runtime /path/to/emmax --jar omicsmatic.jar --out controls
python3 tools/literature/emmax_native_association_controls.py --reference controls --jar omicsmatic.jar --out association-check
```

The prefix `panel` selects `panel.tped` and `panel.tfam`. The adapter checks executable digests. To use `2012-02-10`, change both the version and the paths. Read `result.ps` and `result.reml` only after successful exit.

The [comparison record](COMPARISONS.json) covers 20 matrix comparisons with 94,288 entries, including 16 undefined entries, and eight association designs with 580 estimable and six singular results. A separate [Steptoe/Morex benchmark](https://kwstat.github.io/agridat/reference/steptoe.morex.pheno.html) compared 223 markers for plant height at MN92 with 149 matched phenotypes. Maximum absolute differences from the original executable were 4.54 × 10⁻¹¹ in effect and 8.42 × 10⁻¹² in P.

## What the study tables show

Use the [public workbook checker](../../gwas-models.md#repeat-the-checks) to repeat the following comparisons.

* [P102](https://doi.org/10.1038/s41588-024-01957-7) used the 2010 module for transcriptome-wide association. Of 278 integrated rows in [Table 18](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549052.1/41588_2024_1957_MOESM3_ESM.xlsx), 157 gene–trait pairs appeared literally in Table 17 and 156 agreed in P. Using the Table 14 dictionary linked 182 rows, of which 180 agreed within 10⁻¹² on the log10 scale. Table 17 lacks tissue identifiers. The separate GEMMA columns describe other analyses.
* [P248](https://doi.org/10.1038/s41588-026-02682-z) used the 2012 version for expression mapping and a fruit-length analysis. The [released scripts](https://zenodo.org/records/20390974) illustrate the study design. In [Table 30](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447089.1/41588_2026_2682_MOESM4_ESM.xlsx), the two-million-base rule at either gene boundary agreed for 103,008 cis and 40,544 trans rows. All 116,902 same-contig distances used base-scale numbers despite the kb header.

These checks establish consistency of specific table fields. Refitting requires the authors' matched predictors, phenotypes, design matrices and relatedness inputs.
