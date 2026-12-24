# Test quantitative traits with REGENIE predictions in Java

For two or more quantitative phenotypes, [test multiple traits in one BED scan](regenie-multi.md). Keep the fitted roster and missingness policy. The single-phenotype instructions below take one LOCO file.

[Test dominant and recessive inheritance](regenie-nonadditive.md) with REGENIE step-2 predictions. Check ALLELE1, expected homozygote counts and sparse Firth diagnostics.

[Test imputed BGEN probabilities](regenie-bgen.md) with matched REGENIE predictions. Check allele order, Oxford sample IDs and INFO. Review the 2.2.4 sex assignment warning before comparing historical results.

[Run single-variant tests on chromosome X](regenie-x.md) with REGENIE predictions for quantitative or binary traits. Check FAM sex, genome build, dosage compensation and chromosome 23 predictions before interpreting the results.

Use `regenie-tools --method qt-java` for an additive, single-variant test of one quantitative phenotype on autosomes 1–22. It reads a PLINK SNP-major BED/BIM/FAM trio and matched leave-one-chromosome-out (LOCO) predictions. Java runs step 2 locally without downloading or launching REGENIE. For step 1, [fit a single quantitative trait in Java](regenie-qt-fit.md) or use the [original fit adapter](omics-2023-2026/REGENIE_WORKFLOWS.md). For a case-control trait use the [native binary test](regenie-bt.md). The original adapter also covers other data formats, binary tests and gene masks.

For multiple variants grouped by gene, [test quantitative burden masks](regenie-burden.md) with the same predictions and trait inputs.

For SKAT, SKAT-O and ACAT-V, [test multiple sites per mask](regenie-vc.md) and audit the effective columns and their weights.

## Choose one input mode

For an existing single-trait quantitative fit, pass `--model FIT_DIR --genome-build b37` or `b38` in place of the phenotype, covariate, RINT and LOCO options below. Keep `--phenotype-columns Y1` and set it to the fitted trait. The model reader checks the declared build, version, prediction list and sealed file hashes. Use the same assembly in both steps. A build declaration cannot establish the coordinates in a BIM file.

For external predictions, give the **exact** phenotype, covariates and preprocessing used for the fit. Each table starts with `FID IID`, followed by named columns. Use whitespace delimiters and `NA` for missing cells. Select covariates explicitly, listing any categorical subset with `--categorical`. A categorical column requires 2–32 observed levels. Java includes an intercept, omits one level and rejects dependent columns. Only complete samples enter the test. Check the exclusions and sample counts.

The uncompressed LOCO header starts with `FID_IID`, followed by one joined key per sample. Each row starts with a numeric chromosome followed by predictions in header order. All eligible keys must be present and unique. The command aligns FID and IID pairs and rejects collisions. Verify the external prediction source independently because joined keys alone cannot prove sample identity.

**Declare the reference allele.** `--allele-order last` sets BIM A2 as reference and counts A1. Use `first` for the opposite convention. The command does no strand or build conversion. Allele strings are case-sensitive. Select a nonnegative `--min-mac` on observed diploid calls. Apply cohort, ancestry, imputation and call-rate QC separately.

## Run the synthetic examples

From the repository root, use a local JAR named `omicsmatic.jar` and a new output directory for each command. Generate `controls` using the replay instructions below, or copy that folder from a machine where upstream execution is permitted.

```sh
java -jar omicsmatic.jar regenie-tools --method qt-java --genotypes src/test/resources/regenie/example_3chr --phenotypes src/test/resources/regenie/phenotype.txt --phenotype-columns Y1 --covariates src/test/resources/regenie/covariates.txt --covariate-columns V1,V2,V3 --loco controls/4.1.3/raw.loco --allele-order last --min-mac 1 --out raw
java -jar omicsmatic.jar regenie-tools --method qt-java --genotypes src/test/resources/regenie/example_3chr --phenotypes src/test/resources/regenie/phenotype.txt --phenotype-columns Y1 --covariates src/test/resources/regenie/covariates.txt --covariate-columns V1,V2,V3 --loco controls/3.1.1/raw.loco --allele-order first --min-mac 5 --out first
java -jar omicsmatic.jar regenie-tools --method qt-java --genotypes src/test/resources/regenie/example_3chr --phenotypes src/test/resources/regenie/phenotype.txt --phenotype-columns Y1 --covariates src/test/resources/regenie/covariates.txt --covariate-columns V1,V2,V3 --loco controls/3.2.2/rint.loco --allele-order last --min-mac 1 --rint true --out transformed
```

Read `results.tsv` in BIM order. For the first example, marker `mog_0` has counted allele `D`, frequency 0.023, N of 500, effect approximately 0.00219838 and standard error 0.124118. `N` counts observed calls among retained samples. Missing genotypes are mean-imputed for the score. `BETA` is per counted allele, `CHISQ` is the squared score statistic and `LOG10P` is the negative base-10 logarithm of the two-sided normal P value.

**Read WARNINGS.md and analysis-status.json before using any estimates.** Check `excluded.tsv` for low MAC, absent calls, monomorphic variants or no residual variance. A missing input skips execution with exit 3. Restore the file. Invalid data, model mismatch or no testable variants give exit 2. Correct the cause and retry in a fresh directory. Failed analyses publish no association table.

## Calculation and validation

Optional rank normalization uses the inverse standard normal CDF at `(midrank − 3/8)/(n + 1/4)` before covariate adjustment. Let `d` be the sample count minus design rank. Residualize the trait on the design and divide it by its residual scale `s = norm(residual)/sqrt(d)`. Subtract the matching LOCO vector to obtain `r`, with `t = norm(r)/sqrt(d)`. For the projected counted dosage `u`, compute `BETA = s (u′r)/(u′u)` and `SE = s t/norm(u)`. Use the null residual scale. No per-marker variance refit is performed. The rank-transformed effect is in transformed units.

| Source | Relevant operation | Release checked |
| --- | --- | --- |
| [P077](https://doi.org/10.1038/s41588-025-02397-7), body paragraphs 56–57 | Adjusted valve-trait GWAS with chromosome-specific predictions | 2.2.4 |
| [P152](https://doi.org/10.1038/s41588-024-01930-4), paragraphs 41–43 | Quantitative single-variant tests, including MAC filtering | 3.1.1 |
| [P147](https://doi.org/10.1038/s41588-025-02370-4), paragraphs 113–114 | Quantitative-mode GWAS of derived traits and baseline phenotypes | 3.2.2 in the software list |
| [R010](https://doi.org/10.1038/s41588-025-02355-3), paragraph 45 | Ancestry-specific additive single-variant tests | 3.2.5 |

The [catalog](catalog-20261221/tool-uses.tsv) records 36 REGENIE uses across 34 papers. This validation covers the quantitative test on synthetic hard calls. It does not reproduce those cohorts, imputed dosage analyses, trait derivation, binary corrections or rare-variant masks. See [upstream options](https://rgcgithub.github.io/regenie/options/) and the [source and executable pins](../../tools/literature/regenie_qt/releases.json).

### Replay the comparison

Where download and execution are permitted, use Python 3 and Linux x86-64 with LF checkout bytes. The first command downloads five pinned upstream archives, checks archive and binary hashes and runs one thread in a temporary directory. Version 3.1.1 uses the static Fortran build because the default binary required a missing libgfortran.so.4. If these prerequisites are unavailable, **skip reference generation** and use existing matched predictions. For the second command, replace the Java and JAR paths as needed.

```sh
python3 -B tools/literature/regenie_qt/reference.py controls
python3 -B tools/literature/regenie_qt/verify.py --java /usr/bin/java --jar omicsmatic.jar --controls controls --out comparison
```

Each of 2.2.4, 3.1.1, 3.2.2, 3.2.5 and 4.1.3 supplies its own fitted predictions. The four checks per release compare 500 default, 500 reversed-reference, 500 rank-normalized and 490 masked-call records. The masked check removes one call in thirteen and applies MAC 50. Ten markers are filtered out per release. Across 9,950 ordered rows the verifier requires matching identities, alleles, N and test labels. It allows 0.51 units of the sixth significant digit plus 1e-9 for the five numeric fields to account for upstream printing. See `comparison.json` for input hashes and maximum absolute errors.
