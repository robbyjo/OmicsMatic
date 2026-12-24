# Paired MSstats protein comparisons in Java

**Check the subject IDs before fitting.** Use the same `SUBJECT` across conditions only for the same biological individual. Give unrelated individuals distinct IDs across the study. Assign each technical injection its own `RUN`. Inspect `WARNINGS.md` and `results/models.tsv` before interpreting a small adjusted P value.

## Run a comparison

Supply log₂ protein abundances in one tab-separated table per normalization. Use [the Java summary command](native-summary.md) or the [original DDA workflow](WORKFLOW.md) to produce run summaries from measured features. Java needs no R installation for this step.

```sh
java -jar "$JAR" msstats compare-native --runs runs.tsv --contrasts contrasts.tsv --out paired
```

Each run must have one group and subject assignment across proteins. Each protein can appear once per run. Keep missing measurements as `NA`. To reproduce the optional coverage percentages, retain the source measurement counts and group order. MSstats 4.8.7 can count features positionally when all conditions are present. Order runs by group and use that same sorted order in the contrast header.

For example, in `runs.tsv` three subjects contribute one measurement in each condition.

```tsv
Protein	GROUP	SUBJECT	RUN	LogIntensities
P1	Control	A	r1	20.1
P1	Control	B	r2	18.6
P1	Control	C	r3	19.7
P1	Treated	A	r4	20.4
P1	Treated	B	r5	19.2
P1	Treated	C	r6	20.2
```

Use a complete, zero-sum row per hypothesis in `contrasts.tsv`. Positive estimates below mean higher abundance under treatment.

```tsv
Label	Control	Treated
Treated_minus_Control	-1	1
```

## How the model is selected

A subject in more than one condition sets the repeated-measures flag for the study. For each protein the model then uses the observed subject and condition combinations after removing missing intensities. The technical replicate branch requires multiple observations in **every** observed combination. Mixed single and replicated cells trigger a warning.

| Observed design | Fitted effects | Test degrees of freedom |
| --- | --- | --- |
| One subject per condition, or independent subjects without full technical replication | Fixed condition means | Runs minus observed conditions |
| Repeated subjects without full technical replication, or independent subjects with technical replication | Condition and a random subject intercept | Residual degrees of freedom of the additive condition and subject fit |
| Repeated subjects with technical replication | Condition, random subject and random subject-by-condition intercepts | Runs minus observed subject and condition combinations |

The native method profiles restricted likelihood over log(1 + variance ratio), including zero. It uses cell means, counts and within-cell sums of squares to solve the generalized least-squares problem. It refines the best coarse interval with Brent's method. A solution at the upper search limit of 24 on this scale is unreportable. The test uses the separate fixed-design degrees of freedom above. The variance estimates use the restricted likelihood scale. Each label defines one Benjamini–Hochberg family of finite tests. See [MSstats 4.8.7](https://bioconductor.org/packages/3.17/bioc/html/MSstats.html) and [the MSstats 4 methods paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10629259/).

## Warnings and next steps

- **Check `competingZero` and `boundary`.** In a subject-only fit, zero variance can be a local minimum of the restricted deviance even when a positive value fits better. Java flags this case using the slope at zero. Compare variance estimates and decisions with the original fit. A near-zero variance component can signal a singular fit. Inspect the individual runs and the fitted R object.
- **Exclude missing or untestable results.** In `results/comparisons.tsv`, require finite effects, positive SE and DF, a finite P value and no issue before testing significance. MSstats assigns a signed infinity and an adjusted P value of zero to `oneConditionMissing`. A missing side supplies no statistical evidence. `noTestDF` with a saturated mixed model keeps DF zero and withholds effect, SE and test statistics. Check the pairing and obtain more independent measurements.
- **Review `aliasedComponents`, `unidentifiable`, `unstableREML` and `zeroResidual`.** Coincident intercepts permit only a combined estimate, so the two component columns stay missing. Check replication and residual variation. Revisit the original feature table with `msstats dda` when needed. A one-subject series supports technical comparisons only.
- **SKIP3** means a required file or runtime is unavailable. Restore the named input or [configure the approved runtime](SETUP.md) for the original workflow. If installation is unavailable, skip that analysis. **FAIL2** means invalid input or no reportable comparison. Review the design and recorded diagnostics before retrying in a fresh output directory.

## Validation and limits

The [comparison report](REPEATED-RESULTS.json) separates three checks.

1. Original MSstats 4.8.7 supplied 144 comparisons, of which 115 had finite tests. Synthetic designs covered repeated subjects, nested technical runs and both intercepts. The package's six-protein standard contributed 107 summaries for 18 runs and a separate artificial blocking check. The block labels simulate pairing. Both JARs agreed on every tested 5% decision. The largest adjusted P difference was 0.00000617. A further 204 [fixed-effect and missingness controls](WORKFLOW.md) also passed.
2. The [MassIVE reanalysis](https://massive.ucsd.edu/ProteoSAFe/reanalysis.jsp?task=975d3ca87d174ba69cda904a2f0c012e) supplies 3,131 proteins, six mice and two tissues. We compared liver minus cerebellum on the 12 deposited sample summaries. Separately optimizing R's restricted deviance and solving the dense covariance system in R gave the same 902 selections as Java among 1,784 testable proteins at adjusted P below 0.05. The largest adjusted P difference was 2.34 × 10⁻⁸. The archived MSstats 3.18.4 analysis used 24 injections. Its historical results answer a different question.
3. **Default lme4 selected 899.** It stopped at zero subject variance for five proteins with better positive solutions. P47941, P56213 and Q9WTL7 crossed 0.05. Inspect all five in the report, particularly Q9WTL7 with its very small residual variance. Java flagged 41 competing solutions. The default R fit issued convergence warnings on 33 rows. Of the untested proteins, 1,165 lacked a condition, 171 had zero test degrees of freedom and 11 had no estimable subject effect. R prints some diagnostics for the saturated fits that Java withholds.

[P032](P032.md) used artMS and MSstats 4.8.7. Its original feature-level measurements and exact settings remain unavailable. These independent checks leave the study fit and licensed MaxQuant execution pending.

## Reproduce the checks

Use [repeated.R](../../../tools/literature/msstats/repeated.R) with MSstats 4.8.7 and MSstatsConvert 1.10.5. For [paired_samples.R](../../../tools/literature/msstats/paired_samples.R), place `experimentalDesign_quant_annotation.csv` and `Meierhofer2016_MaxQuant_sampleQuant_byMSstats.csv` from the linked public reanalysis together in `mouse-files`. The sample comparison uses lme4 2.0.6. Use Python 3.11 or newer for [the comparison script](../../../tools/literature/msstats/repeated.py). Run from the repository root with unused output directories.

```sh
Rscript --vanilla tools/literature/msstats/repeated.R controls
Rscript --vanilla tools/literature/msstats/paired_samples.R mouse-files mouse
python3 tools/literature/msstats/repeated.py --jar "$JAR" --controls controls --mouse mouse --out checked
```
