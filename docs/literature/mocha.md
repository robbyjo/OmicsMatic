# MoChA array calls and serial mosaic event statistics

**Check the version and warnings before using results.** [R019](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649601/) reports MoChA v10.2.0. All 21 available [caller source revisions](https://github.com/freeseek/mocha/commits/master/mocha.c) examined use date versions. No exact correspondence was established. The adapter checks the [2025-08-19 version](https://github.com/freeseek/mocha/blob/90dd8941607f52df1150e6fa33832ae164c76084/mocha.c). The separate Java analysis uses the authors’ released tables.

**If a command stops**, read WARNINGS.md and analysis-status.json. SKIP3 means a required file, executable, index or plugin is missing. Supply the indicated item or install it if permitted. Otherwise skip the affected command. FAIL2 means the input, version or execution failed. Correct the reported problem and choose a new output directory before retrying.

## Call mosaic chromosomal alterations

```
java -jar omicsmatic-<version>.jar mocha call --bcftools /path/to/bcftools --input phased.bcf --genome GRCh38 --out run
```

Provide an indexed human SNP-array BCF or compressed VCF with phased GT calls, B-allele frequency (BAF), log R ratio (LRR), and ALLELE_A, ALLELE_B and GC annotations. Omit the sequencing depth field AD. Verify sample order, phasing, array calibration and genome build upstream. The header checks cannot establish the quality of those measurements. GRCh37 and GRCh38 are accepted. The reference comparison used GRCh38. The command runs the plugin with its default calling settings. It does not reproduce unreported cohort filters, phasing or manual review.

For an isolated Linux installation, use the [bcftools 1.20 source archive](https://github.com/samtools/bcftools/releases/tag/1.20) and the [pinned MoChA sources](https://github.com/freeseek/mocha/tree/90dd8941607f52df1150e6fa33832ae164c76084). Follow the [upstream installation guide](https://github.com/freeseek/mocha/blob/90dd8941607f52df1150e6fa33832ae164c76084/README.md) using the pinned revision. Copy mocha.c, mocha.h, beta_binom.h and genome_rules.h to the bcftools source tree’s plugins directory. In that tree, build the executable and plugin together.

```sh
make -j 3 bcftools plugins/mocha.so
export BCFTOOLS_PLUGINS="$PWD/plugins"
./bcftools plugin -l
```

Confirm that mocha appears. Pass the full path of this bcftools build to the command. Review caller.log, stats.tsv, calls.tsv and annotated.bcf. The adapter preserves the caller’s warnings, including limited cohort adjustments on small panels. A zero-row calls table can reflect detection limits.

The Linux comparison uses 7,200 synthetic autosomal array markers across four samples. The plugin called CN-LOH, loss and gain and left the fourth sample uncalled. The Java invocation and direct invocation agreed on the call table, sample table and all 7,200 decoded BCF records. **The original caller warned that four samples were too few for median and regression adjustments.** This is a software comparison. No original array intensities or patient slides were processed.

## Summarize reviewed serial events

```
java -jar omicsmatic-<version>.jar mocha serial --calls mocha_df.minimum.csv --timepoints mocha_timepoints.minimum.csv --out series
```

The serial command takes the two reviewed comma-separated tables from the [authors’ data directory](https://github.com/kbolton-lab/PARPCarbo_CH/tree/a2023efc2d0cf73ba67271f7b58673febd577997/data). It runs in Java without the plugin. The figures require manually linked timepoints and reviewed cell fractions, so do not feed raw calls.tsv directly into this command. The software never rescues events automatically.

* [Figure 4](https://github.com/kbolton-lab/PARPCarbo_CH/blob/a2023efc2d0cf73ba67271f7b58673febd577997/PARPiCarbo_CH.Rmd#L2434-L2458) uses chrom and type for the study arm. copy-change.tsv retains the signed fractions used in the mirrored figure. The source calculates its denominator from all 217 retained records before excluding sex chromosomes for display. The two external comparator cohorts are outside this calculation.
* [Figure 5A](https://github.com/kbolton-lab/PARPCarbo_CH/blob/a2023efc2d0cf73ba67271f7b58673febd577997/PARPiCarbo_CH.Rmd#L2524-L2549) uses the supplied growth_rate for each eligible mCA. growth.tsv independently checks log(cf_post / cf_pre) divided by change_in_days, using positive reviewed fractions. Nonfinite and missing rates are excluded from regression. Two Gaussian regressions produce the three coefficients, standard errors, residual degrees of freedom and two-sided t probabilities in contrasts.tsv. The treated-only comparison refits the variance. The source treats repeated observations as separate events.
* [Figure 5B](https://github.com/kbolton-lab/PARPCarbo_CH/blob/a2023efc2d0cf73ba67271f7b58673febd577997/PARPiCarbo_CH.Rmd#L2585-L2604) uses event, PatientID, Cohort and mCA_Detected. detection.tsv counts each patient once per cohort and detection category. A person may contribute to more than one category. The released tables contain 41 such pairs among 37 distinct patients. This denominator does not estimate cohort prevalence.

## Verification

Run [verify.py](mocha/verify.py) with Python 3.11 or newer. The original [R analysis](https://github.com/kbolton-lab/PARPCarbo_CH/blob/a2023efc2d0cf73ba67271f7b58673febd577997/PARPiCarbo_CH.Rmd) and the two public input CSV files must be together in the specified folder. Their hashes are checked before any R code runs. Install dplyr and data.table in a permitted R library. The study check runs the source data preparation and checks the two corresponding glm fits in R. On the released tables the Java results agreed within 1e-12. The maximum difference between recomputed and reported daily growth rates across 57 eligible rows was below 5e-10.

```sh
python docs/literature/mocha/verify.py --jar omicsmatic-<version>.jar --source study --out study.json
python docs/literature/mocha/verify.py --jar omicsmatic-<version>.jar --bcftools /path/to/bcftools --out plugin.json
```
