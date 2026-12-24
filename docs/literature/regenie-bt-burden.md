# Case-control gene burdens with REGENIE predictions

For [fixed five-predictor memberships](regenie-five.md), supply `--five-votes DIR` and an explicit assembly. Omit `--site-maf-lt` and independent frequency bins.

Use `regenie-tools --method bt-burden-java` to test one binary trait against gene masks in autosomal PLINK BED data. The Java step runs offline with existing leave-one-chromosome-out (LOCO) predictions. The [original fit adapter](omics-2023-2026/REGENIE_WORKFLOWS.md) can provide step 1.

**Check the design first.** Confirm the case definition, coding, assembly, sample identifiers, covariates, counted allele and LOCO scale. Incorrect coding can reverse the interpretation of an association. Check case and control counts in `results.tsv`, the actual sites in `membership.tsv`, exclusions and any warnings before interpreting estimates or adjusted results.

## Choose the inputs

1. Use the [binary input conventions](regenie-bt.md). Supply either a single-trait sealed binary model and its genome build or the original phenotype and covariate tables with chromosome-specific logit offsets. Direct inputs default to controls coded 0 and cases coded 1. For codes 1 and 2 supply `--binary-coding 1/2`. The analysis excludes incomplete phenotype and covariate rows. Binary inputs cannot use rank normalization.
2. Supply the [set, annotation and mask files](regenie-burden.md). With `--allele-order last`, BIM A2 is reference and A1 is counted. For each mask and bin, `max` takes the largest observed dosage, `sum` adds dosages and `comphet` caps their sum at two. Comphet cannot establish phase. Sum requires additive coding.
3. Specify a new `--out` directory and the filters below. The default association test is additive. Use `--test dominant` to code any positive dosage or `--test recessive` to code a dosage of two. Missing mask calls receive the observed mean after recoding.

| Option | What it controls |
| --- | --- |
| `--site-maf-lt F` | Optional strict site filter using observed minor allele frequency in the complete analysis sample. Equality is excluded. For a different reference population, preselect the sites using that population. |
| `--aaf-bins CSV` | Cumulative alternate allele frequency cutoffs, inclusive. A singleton bin is automatic. Max masks carry singletons into smaller bins. Check `carried_singleton` entries. |
| `--min-mac C` | Minimum count on the completed mask before recoding. Max and comphet use the minor count. Sum uses the total dosage. |
| `--min-homs H` | Optional minimum observed count of dosage two for recessive masks. |
| `--adjust bh` | Benjamini–Hochberg adjustment across genes separately within each mask and bin for this trait and test. |

## Choose the correction

Use `--correction none` for the default score test, `firth` for joint penalized logistic regression or `firth-approx` for a fixed penalized null fit. Supply `--p-threshold P` with either Firth method. A score p-value strictly below the threshold triggers correction. The [single-marker guide](regenie-bt.md) describes the likelihood and SE conventions. Binary burdens retain the original mask orientation even for a frequency above 50%. See [upstream mask processing](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Masks.cpp) and the [option reference](https://rgcgithub.github.io/regenie/options/).

For approximate Firth, Java defaults to all samples. Specify `--approx-carriers true` for the 4.1.3 sparse optimization. This restricts the fit when MAC is below 50 and at most half the imputed, coded dosages are nonzero. Carriers in that calculation have coded dosage above 0.0001. Use `--firth-se true` only when the study back-calculates SE from the likelihood ratio.

**Read the selected method on each row.** SCORE_LOG10P records the initial score test. CORRECTION identifies the method behind BETA, SE, CHISQ and LOG10P. Log probabilities are minus log10 p. The three frequencies use unrecoded observed mask dosages and are divided by site count for sum masks. N, N_CASES and N_CONTROLS count observed mask calls. Review missing calls and NA frequencies if a group lacks observations.

## Study settings and examples

- [P090, dilated cardiomyopathy](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631752/) used REGENIE 3.2.4, protein-truncating variants with MAF below 0.001, Firth correction and different minimum counts. The UK Biobank binary cutoff was 20 and the Genomics England cutoff was 3. The synthetic example tests both and adds a separate missense control. Its correction threshold of 0.01 is a test choice. The paper also reports adjustment across tested genes.
- [P154, DeepRVAT](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525182/) used maximum dosage with missense and predicted loss-of-function masks and approximate Firth below 0.01. The example uses synthetic classes and the 4.1.3 carrier setting. It does not train or apply a DeepRVAT model.
- [R044, Pakistan Genome Resource](https://pmc.ncbi.nlm.nih.gov/articles/PMC13489957/) used additive and recessive binary logistic models with Firth fallback. The example exercises a recessive threshold on simulated genotypes. Its numerical thresholds are test choices. Batch-specific fitting and cohort meta-analysis require additional work.

The [verifier](../../tools/literature/regenie_bt_burden/verify.py) creates the example files in temporary storage and executes these commands. Substitute your JAR and matched inputs. The 2,000-person frequency-boundary control uses zero offsets to match upstream `--ignore-pred`. **Use the actual fitted LOCO values for a two-step study.** The 500-person panel uses predictions from a real step-1 fit on simulated data.

```sh
java -jar omicsmatic.jar regenie-tools --method bt-burden-java --genotypes example_3chr --phenotypes phenotype_bin.txt --phenotype-columns Y1 --covariates covariates.txt --covariate-columns V1,V2,V3 --loco fit_1.loco --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --mask-rule max --aaf-bins .5 --test recessive --adjust bh --min-homs 2 --correction firth --p-threshold .05 --out java-recessive-firth --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method bt-burden-java --genotypes cardiac --phenotypes cardiac.txt --phenotype-columns Y1 --loco unadjusted.loco --allele-order last --min-mac 20 --set-list cardiac-sets.txt --annotations cardiac-annotations.txt --masks cardiac-masks.txt --mask-rule max --aaf-bins .001 --test additive --adjust bh --site-maf-lt .001 --correction firth --p-threshold .01 --out java-ukb --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method bt-burden-java --genotypes cardiac --phenotypes cardiac.txt --phenotype-columns Y1 --loco unadjusted.loco --allele-order last --min-mac 3 --set-list cardiac-sets.txt --annotations cardiac-annotations.txt --masks cardiac-masks.txt --mask-rule max --aaf-bins .001 --test additive --adjust bh --site-maf-lt .001 --correction firth-approx --p-threshold .01 --approx-carriers true --out java-approx --no-config --no-log
java -jar omicsmatic.jar regenie-tools --method bt-burden-java --genotypes example_3chr --model model --genome-build b37 --phenotype-columns Y1 --allele-order last --min-mac 1 --set-list fixture/sets.txt --annotations fixture/annotations.txt --masks fixture/masks.txt --mask-rule max --aaf-bins .5 --test additive --adjust bh --out java-sealed --no-config --no-log
```

## Warnings and recovery

**FIRTH FAILED** means the corrected estimate is unavailable. No uncorrected estimate is substituted. Review `excluded.tsv`, the design and separation. **BH WITHHELD** means at least one attempted test in a family failed or was degenerate. Its surviving rows show NA adjusted values and INCOMPLETE in `bh.tsv`. Fix the problem before interpreting that family. Empty bins and pre-test count exclusions do not enter the family. Check the ATTEMPTED and FAILED counts against the intended testing universe. Do not pool independently adjusted families.

**SKIP3** means a prerequisite is missing. Restore the named file or install the dependency where permitted. **FAIL2** means the analysis failed. Check phenotype coding, full-rank covariates, model hashes, thresholds and available cases, then use a fresh output path. If a transaction can be created, these runs retain `WARNINGS.md` and `analysis-status.json` and withhold association tables.

## Reproduce the comparison

```sh
python tools/literature/regenie_bt_burden/verify.py --jar /path/to/omicsmatic.jar --regenie /path/to/regenie --rscript /path/to/Rscript
```

Use Python 3.11+, Java 17+, REGENIE 4.1.3 and base R. For a Cygwin executable supply `--cygwin-bin C:/cygwin64/bin` and use LF input files. The [report](regenie-bt-burden/RESULTS.json) covers 591 scores in 20 scenarios, including 204 corrected rows. The verifier checks identities, allele frequencies, case and control counts, literal site lists, the initial score for stress tests, correction choice, final estimates, 371 adjustment families, five sealed-model tables and failure behavior.

The maximum absolute difference in LOG10P was below 0.000004. In a stress test with correction below 0.99, weak signals and few carriers produced larger differences in BETA (up to 0.002594) and back-calculated SE (up to 0.026476). The [independent R optimizer](../../tools/literature/regenie_bt_burden/check.R) checked eight fits involving the singleton and the mask with the largest SE discrepancy. All five numerical fields agreed with Java within 0.0000001. Check borderline findings with the relevant historical release. These simulations establish neither cohort replication nor version equivalence.
