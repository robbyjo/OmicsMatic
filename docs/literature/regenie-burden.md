# Quantitative gene burden tests with REGENIE predictions

For [fixed five-predictor memberships](regenie-five.md), use `--five-votes DIR` and an explicit assembly. This mode preserves the original study bins when the complete analysis sample changes.

Use `regenie-tools --method burden-java` to test one quantitative phenotype against sets of annotated autosomal variants. It reuses [the Java quantitative score test](regenie-qt.md) after collapsing genotypes. It requires matched leave-one-chromosome-out (LOCO) predictions from step 1. This mode runs locally without REGENIE once those predictions exist.

**Check the counted allele and the fit first.** Set `--allele-order` to the position of the **reference** allele in the BIM file. With `last`, Java counts the first allele. Reversing the order changes site frequencies and can change mask membership. Match the phenotype, covariates, transformation, genome build and sample identifiers to the fit. An external prediction file cannot establish those choices by itself.

For [case-control burdens](regenie-bt-burden.md), supply a binary prediction model with logit offsets. Review observed cases and controls, the selected Firth method and any failed scores before adjusting across genes.

For [joint quantitative SBAT and GENE_P](regenie-sbat.md), use additive max masks and specify the variance-component cutoff. Check which columns remain independent before interpreting the fitted coefficients.

For [SKAT, SKAT-O and ACAT-V in Java](regenie-vc.md), use the same step-1 inputs with an explicit frequency cutoff. A variance-component test can retain distinct variant effects within a mask.

## Run a test

Prepare the PLINK BED/BIM/FAM trio and [R010-style mask files](metabolite-masks.md). The examples use names from the [simulation verifier](../../tools/literature/regenie_burden/verify.py). Replace the paths with your own inputs. Use new output directories.

```sh
java -jar omicsmatic.jar regenie-tools --method burden-java --genotypes example_3chr --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --mask-rule max --aaf-bins 0.5 --test additive --out java-r010 --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method burden-java --genotypes example_3chr --phenotypes phenotype.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list fixture/syn-sets.txt --annotations fixture/syn-annotations.txt --masks fixture/syn-masks.txt --mask-rule max --aaf-bins 0.5 --test additive --out java-syn --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method burden-java --genotypes example_3chr --model model --genome-build b37 --phenotype-columns Y1 --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --mask-rule max --aaf-bins 0.5 --test additive --out java-sealed --no-config --no-log
```

The first two examples test the annotated masks and synonymous controls separately. The third uses a sealed single-trait model from the [fit adapter](omics-2023-2026/REGENIE_WORKFLOWS.md). The simulation's 0.5 bin and MAC of 1 exercise edge cases. Set thresholds appropriate to your study before interpretation.

Use whitespace-delimited files without headers. Prefer LF line endings when sharing files with the Cygwin executable. During comparison, CRLF set lists caused that executable to drop the last variant of each set. Java reads either line ending.

| Input | Columns | Example |
| --- | --- | --- |
| `--set-list` | Unique set ID, chromosome 1–22, reporting position, comma-separated BIM IDs | `G 1 777 v1,v2` |
| `--annotations` | Variant, set, one category per selected pair | `v1 G lof` and `v2 G mis` on separate lines |
| `--masks` | Unique mask name, comma-separated categories | `M lof,mis` |

A variant can have different annotations in different sets. Masks can overlap. All selected IDs must resolve on the specified chromosome. Multiple rows for one selected pair fail. Extra annotations outside the requested memberships are counted and ignored.

## Review each mask

1. Inspect `sites.tsv` for alternate allele count, observed sample size and exclusion reason. The analysis uses polymorphic sites with observed hard calls among aligned complete samples. The alternate allele frequency (AAF) is unfolded. A singleton has **one alternate allele**.
2. Review `membership.tsv` by mask ID, including candidates later excluded. Java builds a singleton bin and up to 12 increasing inclusive AAF cutoffs from `1e-7` to `1` (`all`). Cutoffs must have distinct labels at six significant digits. In a cumulative max mask, a singleton above a numeric cutoff still contributes. Such entries are marked `carried_singleton`. The upstream SNP list can omit them. For sum and comphet masks, raise the smallest cutoff to cover selected singletons or the analysis stops to prevent ambiguous dosage.
3. Choose a collapse rule. `max` takes the highest called dosage per sample. `sum` adds called dosages. `comphet` caps the sum at two and provides no evidence of phase. One observed site keeps the sample. With every contributing site missing, Java imputes the observed mean after coding. Use `--test additive` (default), `dominant` (any copy) or `recessive` (two copies). Sum supports additive tests only.
4. Review `excluded.tsv` for empty, monomorphic, low-count and zero-variance masks. The minimum MAC applies to the collapsed mask before recoding. For max and comphet, Java uses the smaller of the two allele counts. Sum uses total alternate dosage and divides that total by twice the observed sample size times the number of included sites for A1FREQ.
5. Read `results.tsv` for set chromosome and position, mask ID, alleles, frequency, observed N, coding, beta, standard error, chi-square and negative log10 P. Observed N and A1FREQ precede recoding and imputation. Each row is a separate unadjusted test. Account for overlapping tests and the study's correction family.

**SKIP3** means a required file is unavailable. Restore the named file or obtain an eligible fit and retry. **FAIL2** means invalid inputs, a mismatched model or no testable masks. Check `WARNINGS.md`, correct the inputs or settings and rerun in a new directory. Do not interpret a skipped or failed run as a null finding.

## Evidence and limits

The [catalog](catalog-20261223/tool-uses.tsv) records 36 REGENIE uses across 34 papers. P090 includes cardiac imaging burdens, P154 compares burden and SKAT, and P207 includes several distinct gene tests. [R010](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513840/) describes exome masks with REGENIE 3.1.1 and a separate analysis with 3.2.5. The [comparison](regenie-burden/RESULTS.json) tests this Java subset against [REGENIE 4.1.3](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Masks.cpp) on simulations. It compares all 365 scores and 397 printed membership lists in 12 runs, with exact IDs, allele labels, test names and observed sample sizes. It allows 5.1e-6 relative or 1e-12 absolute error for printed numerical fields. It also checks sealed-model equivalence, an altered prediction, missing input and invalid settings. No study cohort or historical software run was reproduced. For binary burdens, other data formats, weighted or joint tests, consult [upstream options](https://rgcgithub.github.io/regenie/options/) and check which tests the original adapter supports.

To replay, use Python 3.11 or newer, Java 17 or newer, an executable JAR and REGENIE 4.1.3 with its runtime libraries. Supply `--cygwin-bin C:/cygwin64/bin` when needed on Windows. Restore the pinned simulation files from Git with LF bytes. Skip this comparison if the original executable is unavailable.

```sh
python -B tools/literature/regenie_burden/verify.py --jar omicsmatic.jar --regenie /path/to/regenie
```
