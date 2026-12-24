# Validate fixed polygenic scores in independent cohorts

[Calibrate six polygenic scores](prs-calibration.md) using the supplied ancestry PCs for P191. The command reads raw score sums, fits a mean and variance for each participant and summarizes observed prevalence by decile.

If you already have validation estimates for multiple traits, [compare models on matched traits](prs-comparison.md). The worked analysis uses Tables S9–S14 of R037.

[The R037 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) assessed discrimination in external cohorts, including an All of Us analysis. This local Java command compares binary outcomes with fixed predictions on authorized data. It also checks published summary estimates. The command does not access the All of Us Researcher Workbench, retrieve records, assign ancestry, calculate scores from genotypes or fit a new model. The original controlled participant analysis remains unverified.

**Choose the case threshold explicitly.** Extended Data Fig. 7 says more than 30 cases. The [authors' plotting script](https://github.com/TPMI-Taiwan/tpmi/blob/4095899922ba9a49e1bf6727b55b6558a6ebac51/figures/plot_fig7_figS3_prs_external_validation.R) uses more than 40. Select `--case-rule caption` for at least 31, `plot` for at least 41 or `all` for at least one. Each estimate also requires a control. These are analytical filters. Follow the applicable rules for access and disclosure before sharing any output, including small counts and exclusions.

## Evaluate held-out predictions

Use a UTF-8 TSV. The small example illustrates format only. A larger score must indicate a higher predicted chance of a case. The first score is the comparison baseline. Use a previously fitted covariate model as a separate score if required. Keep training and validation participants separate.

```tsv
cohort	trait	sample	outcome	baseline	combined
A	trait1	id1	1	0.1	0.6
A	trait1	id2	1	0.4	0.3
A	trait1	id3	0	0.2	0.4
A	trait1	id4	0	0.3	0.3
```

```sh
java -jar omicsmatic-0.4.1.jar prs-validation evaluate --input validation.tsv --scores baseline,combined --case-rule all --out results
```

Use one record per sample within each cohort and trait. Supply 1 for a case and 0 for a control. A literal `NA` in the outcome or any selected score excludes that observation from every model in the group. Check `exclusions.tsv` before comparing groups. The case threshold applies after these exclusions. Blank values, duplicate identities and non-finite predictions fail validation. Aggregate output omits participant IDs.

* `auc.tsv` reports the probability that a randomly selected case scores higher than a control, with half credit for ties. A reversed prediction stays reversed. The marginal standard error uses the [auctestr 1.0.0](https://github.com/cran/auctestr/blob/1.0.0/R/auc_compare.R) Hanley–McNeil calculation with observed case and control counts.
* `paired.tsv` subtracts the first AUC from each subsequent AUC on the same observations. Its standard error uses the [paired DeLong estimator](https://pubmed.ncbi.nlm.nih.gov/3203132/), an additional diagnostic. It sums the two sample variances of class-specific placement differences divided by the respective class sizes. If either class has fewer than two members, uncertainty is `NA`. Use independent participants. Family clustering or repeated observations require different inference.
* Normal intervals use the estimate plus or minus 1.96 standard errors. Values outside the unit interval are retained. Treat a zero standard error, tiny group or boundary AUC cautiously. These are discrimination measures, with no assessment of calibration or clinical utility.

## Check estimates supplied by a study

```tsv
cohort	trait	model	cases	controls	auc	se
A	trait1	ModelA	39	242	0.61	0.047
A	trait1	ModelB	39	242	0.64	0.038
```

```sh
java -jar omicsmatic-0.4.1.jar prs-validation reported --input summary.tsv --case-rule caption --out estimates
```

Supply one row per cohort, trait and model. Enter proportions on a zero-to-one scale. The command preserves the provided standard error, as the plot code does for All of Us and UK Biobank. The summary table lacks the joint information needed for a paired test. Confirm case definitions, model versions, baselines and denominators before comparing study results.

**SKIP3** means the input is unavailable or no estimate passed the selected rule. Check the path, missing values, case count and presence of both classes. Keep a prespecified threshold when reporting a study. **FAIL2** means an invalid option, record or calculation. Correct the diagnostic and run in a new directory. Read `WARNINGS.md` when present and check `analysis-status.json` before using any tables.

## Verification

Run [the synthetic comparison](prs-validation/verify.py) with Python, NumPy and SciPy. Use an existing scratch directory and a new output path.

```sh
python docs/literature/prs-validation/verify.py --source DIR --java JAVA_EXE --jar JAR_FILE --out NEW.json
```

The synthetic checks include 84 AUC estimates and 70 paired differences, plus tied scores, missing data, small groups and both published case rules. [The public study audit](prs-validation/audit_paper.py) separately checks the authors’ workbook, article, figure and plotting script with Python, openpyxl, NumPy and Pillow. It needs internet access to those public files.

```sh
python docs/literature/prs-validation/audit_paper.py --out NEW-ARTICLE.json
```

**What the figure can establish.** For the All of Us East Asian group, 6,895 is the reported cohort size. The nine displayed pairs give approximate TPMI-derived AUCs from 0.520 for migraine to 0.709 for gout. Six point estimates favor the TPMI model, two favor the UK Biobank model and one is unresolved at the plot’s precision. These are estimates from figure positions, with no test of differences. The original per-trait denominators, exact input estimates and external covariate adjustments are unavailable. For UK Biobank, the methods and figure give 1,572 East Asian participants while Results gives 9,893. Preserve that discrepancy when interpreting the plot.
