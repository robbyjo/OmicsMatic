# Test BGEN genotype probabilities with REGENIE predictions

[Apply imputed-panel QC to REGENIE](regenie-qc.md) for R038, R040 or P250. Check the sample roster, marker IDs and the source of each INFO score.

[Test dominant and recessive inheritance](regenie-nonadditive.md) with REGENIE step-2 predictions. Check ALLELE1, expected homozygote counts and sparse Firth diagnostics.

Use `regenie-tools --method qt-java` for quantitative traits or `bt-java` for binary traits. These single-variant additive tests run in Java with either a sealed fitted model or phenotype-specific leave-one-chromosome-out (LOCO) predictions. The [original REGENIE adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) supports fitting the predictor. See the [quantitative](regenie-qt.md) and [binary](regenie-bt.md) guides for the two prediction scales and the original model settings.

**Check the study's reference allele, sample order and genome build.** For studies using an Oxford sample file with REGENIE 2.2.4, verify the actual sex strata and chromosome X allele counts before comparing estimates. The [2.2.4 reader](https://github.com/rgcgithub/regenie/blob/v2.2.4/src/Geno.cpp#L395-L441) appended two sex flags for header lines. That could assign another person's sex to a sample even when IDs matched. [Version 3.1.1](https://github.com/rgcgithub/regenie/blob/v3.1.1/src/Geno.cpp#L422-L447) reads sex inside the sample branch. Java keeps each person's actual sex attached to their ID, including with `--x-profile 2.2.4`. Only the synthetic verification code simulates the header problem.

## Run the analysis

The examples use the fixture from the reproduction instructions below. Replace every path, covariate, profile and cutoff with the study settings. Here the first calculation counts the first allele and the second calculation counts the last allele. The last example exercises an approximate Firth correction using a deliberately permissive threshold.

```sh
java -jar omicsmatic.jar regenie-tools --method qt-java --format bgen --genotypes check/synthetic/example.bgen --sample check/synthetic/example.sample --phenotypes check/synthetic/phenotypes.txt --phenotype-columns QT --loco check/synthetic/QT.loco --covariates check/synthetic/covar.txt --covariate-columns AGE --allele-order last --genome-build b38 --min-mac 5 --min-info 0.8 --out example-qt
java -jar omicsmatic.jar regenie-tools --method bt-java --format bgen --genotypes check/synthetic/example.bgen --sample check/synthetic/example.sample --phenotypes check/synthetic/phenotypes.txt --phenotype-columns BT --loco check/synthetic/BT.loco --covariates check/synthetic/covar.txt --covariate-columns AGE --allele-order first --genome-build b37 --min-mac 1 --out example-bt
java -jar omicsmatic.jar regenie-tools --method bt-java --format bgen --genotypes check/synthetic/example.bgen --sample check/synthetic/example.sample --phenotypes check/synthetic/phenotypes.txt --phenotype-columns BT --loco check/synthetic/BT.loco --covariates check/synthetic/covar.txt --covariate-columns AGE --allele-order last --genome-build b38 --min-mac 5 --correction firth-approx --p-threshold 0.5 --approx-carriers true --out example-corrected
```

* **Input.** Supply the full BGEN filename. The reader streams unphased, biallelic layout 2 variants, diploid ploidy 2, 1 to 32 probability bits, with no compression, zlib or Zstandard. It checks declared block lengths, probability bounds, padding and missing flags. Use chromosomes 1–22 or X (23), positive positions and unique, nonmissing rsIDs. The rsID field supplies the output ID. Variant IDs are retained to detect duplicates. Alleles have a 1 MiB limit. Compressed blocks are limited to twice the decoded length plus 65,536 bytes. Haploid records, phased probabilities and multiallelic variants require separate handling.
* **Samples.** Provide Oxford columns `ID_1 ID_2 missing sex`, then a types row starting `0 0`. Use 1 for male, 2 for female, and 0 or NA for unknown. With embedded IDs, supply consistent FID_IID pairs or unique IIDs in exactly the same order. Without a sample file, only unambiguous embedded FID_IID pairs with a single underscore can identify participants. A sample file with sex in column four is required for chromosome X or `--sex-specific male|female`. Verify externally that Oxford rows match BGEN order when IDs are absent.
* **Chromosome X.** Supply `--genome-build b37|b38` and prediction row 23. Use diploid-coded probabilities, including for male non-PAR samples. See the [version and pseudoautosomal boundary rules](regenie-x.md). `--skip-dosage-comp true` is available with the 4.1.3 profile. A dosage of one cannot establish a heterozygous call. The X audit therefore reports NA for the male heterozygote count.
* **Alleles.** `--allele-order first|last` identifies the reference (ALLELE0). The other allele (ALLELE1) is counted. With posterior probabilities $p_0,p_1,p_2$ for zero, one or two copies of that counted allele, the dosage is $d=p_1+2p_2$ and posterior variance is $v=p_1+4p_2-d^2$. Reversing the reference exchanges the homozygote probabilities.
* **Filtering.** Specify `--min-mac` of at least 0.5. Allele counts use unrounded expectations. The optional `--min-info` is inclusive and must be in [0, 1]. An omitted threshold leaves negative INFO eligible. Confirm whether the paper applied a strict greater-than filter, a separate panel quality measure or a threshold before subset selection. These decisions can change marker admission.
* **INFO.** For the observed samples, let $f$ be the reported counted-allele frequency and $n$ the number observed. The [REGENIE BGEN calculation](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Geno.cpp#L3077-L3146) uses $1-\sum v/[2nf(1-f)]$, with 1 at fixed frequency. The denominator retains $2n$ and the numerator retains the original diploid uncertainty even when male regression dosage is halved. Missing calls contribute to neither. Mean imputation occurs only after filtering, on the model dosage scale.

## Interpret results and warnings

Read `analysis-status.json`, `WARNINGS.md` and `manifest.yaml` first. **SKIP3** indicates a missing local input. Restore it only if permitted. **FAIL2** indicates malformed data, an incompatible design or a failed analysis. Verify the sample and prediction rosters, ploidy, covariates and thresholds before retrying in a new output directory. Do not interpret incomplete output.

| File | What to verify |
|---|---|
| `results.tsv` | Additive estimates for ALLELE1, observed N, A1FREQ and INFO. Negative INFO appears as NA except with the 2.2.4 profile. Check the score and correction fields on binary traits. |
| `dosages.tsv` | Every input variant, probability precision, observed N, AN, AC, MAC, regression mean, sum of posterior variances and raw signed INFO. In binary tests inspect case and control counts and frequencies separately. |
| `excluded.tsv` | Missing calls, monomorphic variants, low MAC, low INFO, zero residual variance or failed corrections. No uncorrected result is substituted for a failed correction. |
| `x-variants.tsv` | Chromosome X region and sex-aware counts for tested and excluded variants. The mean model dosage can differ from twice A1FREQ. |

## Paper evidence and validation

The [catalog](catalog-20261223/README.md) records the individual study roles. The checks below use eight articles. Only R047 is used here to establish the BGEN file format. Other papers describe association procedures with imputed data or dosages.

| Study | What to preserve |
|---|---|
| [R047](https://doi.org/10.1038/s41586-025-09272-9) | The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describes biallelic BGEN 1.2 and prefilters including MAC ≥25. It does not establish a REGENIE release or minimum INFO threshold. Retain cohort QC and the distinction between cohort fits and meta-analysis. |
| [P107](https://doi.org/10.1038/s41588-026-02713-9) | Dosages and Firth regression were used for REGENIE cohorts. Distinguish SNPTEST and PLINK2 analyses. |
| [P168](https://doi.org/10.1038/s41588-026-02697-6) | REGENIE 4.0 tested imputed and sequenced variants separately for plasma protein traits. |
| [P186](https://doi.org/10.1016/j.ajhg.2024.10.018) | FinnGen women, REGENIE 2.2.4 and both additive and recessive hypotheses. For the recessive analysis see the [inheritance guide](regenie-nonadditive.md). A female-only cohort alone provides no evidence of which sample reader was used. |
| [P216](https://doi.org/10.1016/j.ajhg.2025.08.016) | Genome-wide prediction preceded testing of 9,607,831 imputed variants. Verify the two different marker panels. |
| [P250](https://doi.org/10.1038/s41588-024-01898-1) | The analysis used approximate Firth, an INFO criterion strictly above 0.7 and a MAC minimum of 400. Match the authors' cohort filters separately. |
| [R010](https://doi.org/10.1038/s41588-025-02355-3) | Additive association with REGENIE 3.2.5, including X. Keep ancestry-specific predictor training and analysis aligned. |
| [R038](https://doi.org/10.1038/s41586-025-09720-6) | Tests of 34 quantitative and binary phenotypes on imputed dosages used LOCO predictions fitted on WGS. |

**What was tested.** Both packages were compared with five checksum-pinned REGENIE releases on simulated data. Across 68 runs with 8-bit and 16-bit zlib files, 1,448 associations were admitted and 184 excluded. Of the associations, 756 were on X, 701 were quantitative and 747 were binary. Twenty used full or approximate Firth correction. All 1,448 were checked independently with NumPy and SciPy. The largest absolute discrepancy with the independent calculations was below 2.68 × 10⁻¹⁰. Unit tests also cover uncompressed and Zstandard data, widths 1–32, malformed inputs and sample mismatches.

**Differences requiring review.** In 2.2.4 the header issue changed 88 associations from four sex-specific runs. A separate diagnostic reproduced all 252 associations for that release within printed precision by simulating its historical flag assignment on the artificial panel. Among comparable records, 36 statistics in 4.1.3 binary tests differed beyond the printing tolerance. Use the intended release and inspect borderline decisions. The [comparison summary](regenie-bgen/RESULTS.json) quantifies these differences. Retain `differences.tsv` when running the verifier.

**Study check.** [R047 Table S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM4_ESM.xlsx) supplies 28,674 marker and allele definitions across 68 quantitative and 228 binary traits, with 20,335 distinct markers. The verifier uses 12 artificial samples and distinct row keys to test the BGEN reader and association outputs. It checks all 23,454 quantitative rows and 5,220 binary rows, including 810 X records, against expected coordinates, counted and reference alleles, frequencies, dosage counts and INFO. It does not recover individual genotypes or reproduce the original cohort regressions, quality control or meta-analysis.

## Reproduce the checks

The native commands require no REGENIE installation. The optional reference generator needs a permitted Linux x86-64 environment with Python 3.11 and access to the [pinned releases](../../tools/literature/regenie_qt/releases.json). Use fresh destinations. On systems without permitted installation or download, skip the dependent analysis. WSL is unnecessary.

```sh
python tools/literature/regenie_bgen/reference.py --out controls --allow-download
python tools/literature/regenie_bgen/verify.py --java java --jar omicsmatic.jar --controls controls --inputs sources --out check
```

For the second command, place the ten files listed in `SOURCES` in [verify.py](../../tools/literature/regenie_bgen/verify.py) under `sources` with the specified names and SHA-256 values. The comparison used Python 3.11.9, NumPy 1.26.4, SciPy 1.11.4 and openpyxl 3.1.5. The [independent calculations](../../tools/literature/regenie_bgen/independent.py) reuse the [binary optimizer](../../tools/literature/regenie_x/independent.py). The [study check](../../tools/literature/regenie_bgen/studies.py) generates only artificial genotype and trait data. Inspect `checked.json`, `differences.tsv` and `studies/study-audit.tsv`. Never use the diagnostic panel as study input.
