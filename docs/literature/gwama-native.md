# GWAMA meta-analysis in Java

Use `gwama-native` to combine independent cohort estimates with inverse-variance fixed effects, DerSimonian–Laird random effects or both. It uses the project's [GWAMA 2.2.2 marker calculations](../../src/main/java/org/jlinalg/meta/GwamaMath.java). The analysis requires Java alone. For the original readers, automatic genomic control and archived software behavior use the [original GWAMA workflow](GWAMA_WORKFLOW_DEVELOPMENT.md). For statistical tests comparing males and females see [gwama-sex](gwama-sex.md).

**Before pooling**, verify participant independence, effect units, genome build and allele strand. Never put a pooled result and its contributing cohort in the same group. Check that cohort names refer to distinct estimates. The program cannot infer participant overlap or resolve ambiguous strands.

## Fit two models

Save the following synthetic data as `estimates.tsv` with tabs between fields. Replace `omicsmatic.jar` with the path to your executable JAR.

```tsv
trait	marker	cohort	ea	nea	beta	se
measurement	rs1	A	A	G	0.5	0.5
measurement	rs1	B	G	A	-2	1
measurement	rs2	A	C	T	0.04	0.03
```

```sh
java -jar omicsmatic.jar gwama-native --input estimates.tsv --scale beta --model both --out pooled
```

For rs1 the first effect allele is A. After reversing cohort B, the two effects are 0.5 and 2. Fixed weights 4 and 1 give a pooled effect of 0.8. The heterogeneity statistic Q is 1.8. The random model estimates a between-study variance of 0.5 and gives an effect of 1.0. The single contributor to rs2 supports an effect estimate only. Ignore heterogeneity measures for a single study.

* The TSV can be plain or gzip-compressed. Use one row per contributing cohort per marker. Leave out genuinely absent estimates. A blank or nonfinite estimate fails the batch. Each trait, optional `stratum` and marker combination must form one contiguous group with unique cohort names.
* By default, the command remembers completed group identifiers to detect returns to an earlier group. For large files, `--sorted true` avoids that set. Supply groups in strictly increasing text order by trait, stratum, then marker. The command still retains one group's rows and any study intercepts. It never sorts the estimates within a group.
* Use uppercase DNA alleles in `ea` and `nea`. The first eligible estimate establishes the effect allele. A literal swap reverses the sign. Resolve strand complements, indel representation and palindromic allele orientation before analysis.
* Choose `--scale beta` for quantitative estimates or `--scale log-or` for log odds ratios, both with `beta` and positive `se`. For `--scale or`, replace those columns with `or` and `lower95`. The log-scale SE is (log OR − log lower limit) / 1.96. Check that the lower limit is positive and strictly below the OR.
* Choose `--model fixed`, `random` or `both`. With `--ldsc true` supply a constant `ldsc_intercept` per trait, stratum and cohort. Only values above 1 inflate SEs. With `--output-lambda L`, a value above 1 adjusts the association probability alone. It does not change Z, SE or the interval. Confirm these corrections are warranted and have not already been applied.

## Apply the P074 filters

The [aortic stenosis analysis](https://doi.org/10.1038/s41588-025-02417-6) used study-level quality criteria, LDSC adjustment, fixed-effect pooling and a sensitivity analysis of selected leads. The example below illustrates the boundaries on synthetic log odds. Save it as `leads.tsv`.

```tsv
trait	stratum	marker	cohort	ea	nea	beta	se	ldsc_intercept	maf	lead_q	imputation_quality	mac
AS	EUR	rs1	F	A	G	0.1	0.1	1	0.001	0.0001	0.3	100
AS	EUR	rs1	A	G	A	0.2	0.1	4	0.001	0.0001	0.31	10
AS	EUR	rs1	B	A	G	-0.7	0.2	0.9	0.001	0.0001	0.7	15
AS	EUR	rs2	A	C	T	0.1	0.1	4	0.0009	NA	0.8	20
```

```sh
java -jar omicsmatic.jar gwama-native --input leads.tsv --scale log-or --model p074 --study-qc true --out selected
```

1. The study filter removes contributions with `imputation_quality` ≤ 0.3 or minor allele count `mac` < 10. Supply complete estimates even on rows to be screened. If the data have already passed this check, omit the two columns or choose `--study-qc false` explicitly.
2. Supply unadjusted SEs. For each intercept above 1, the command multiplies SE by the square root of that intercept. No output lambda adjustment is allowed in this mode.
3. Supply the same aggregate minor allele frequency `maf` on every row in the group. The command requires two or more contributing studies at MAF ≥ 0.001 and four or more below it. The MAF must come from the appropriate analysis population.
4. Put the reported heterogeneity q value of each independently selected lead in `lead_q`, repeated across its rows. Use `NA` for other markers. The command runs an additional random-effects fit only for retained leads with q < 0.05 / 261. A q of 0.0002 exceeds that cutoff. The command does not select independent leads, estimate LD or substitute a computed Q-test P for this field.

Cohort F is excluded at the quality boundary. A becomes the reference cohort. The two retained SEs are both 0.2, and the fixed effect is 0.45. The lead passes the sensitivity criterion. The second marker has too few studies and appears only in the audit tables.

## Read the results

| File | Review |
| --- | --- |
| `results.tsv` | Each fit, effect scale, SE, 95% interval, Z, probabilities, Q, I² as a fraction and τ². The heterogeneity diagnostics come from the fixed fit. OR columns apply to both odds scales. |
| `contributions.tsv` | Original alleles, effects on the analysis scale, swaps, adjusted SEs, study inclusion and unnormalized model weights. Excluded rows or unrequested models have no fitted weights. |
| `decisions.tsv` | Group membership counts, reported MAF and lead q, retention, sensitivity selection and reason. An analysis can validly retain zero markers. |
| `WARNINGS.md` and `analysis-status.json` | Read these even on success. For exit 3 restore the missing file or skip the analysis. For exit 2 correct the reported group, columns, options or numerical problem and retry in a new directory. |

**Check P values near a decision threshold.** The historical `p` and `neg_log10_p` use GWAMA's polynomial approximation. The separate `normal_p` and `normal_neg_log10_p` use the two-sided normal tail. `chi2_neg_log10_q_p` uses an upper-tail calculation for Q when defined. Compare these fields when probabilities round to zero. The original zero, NaN and infinity states remain visible. Review the warning count of disagreements at P < 5 × 10⁻⁸ before selecting variants.

## Study coverage and verification

* [R011](https://doi.org/10.1038/s41588-025-02372-2) used fixed inverse-variance pooling. Give each cardiac MRI measurement its own trait name and restrict inputs to the selected leads.
* [R047](https://doi.org/10.1038/s41586-025-09272-9) used GWAMA for random effects across ancestry summaries and [METAL](metal-native.md) for fixed effects. Confirm the original settings before comparing them with the Java estimator.
* [P128](https://doi.org/10.1038/s41588-026-02722-8) used GWAMA 2.1. Keep the Japanese and Korean analysis, the EADB and FinnGen analysis and the PRS-strategy analysis separate. Historical 2.1 compatibility and the downstream score workflows remain unverified.
* [R035](https://doi.org/10.1038/s41586-025-08771-z) used separate sex-specific, combined and between-sex analyses. Use `gwama-sex --profile r035` to test differences between strata.

The [reference comparison](gwama-native/RESULTS.json) uses saved GWAMA 2.2.2 C++ values and independent synthetic data. Run from the repository root with Python 3.11 or later and base R. If unavailable and installation is prohibited, skip the affected check and keep its status unverified.

```sh
python -B tools/literature/gwama_native/verify.py --java java --jar omicsmatic.jar --out marker-check
Rscript --vanilla tools/literature/gwama_native/compare.R java omicsmatic.jar r-check
python -B tools/literature/gwama_native/studies.py --source article-files
```

For the last check, use the article versions listed in the results. Name the XMLs by their catalog identifiers, for example `P074.xml`, and the supplementary Word file `R047.docx`. The checks verify the method mappings and numerical implementation. They do not establish reproduction of the original studies.


## What the published tables can verify

**Resolve the P074 allele conflicts before pooling.** In [the aortic stenosis supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807872/), the printed study directions and risk allele frequencies in ST3 retain all 261 leads. Using the printed heterogeneity probabilities selects exactly the two entries in ST4. The locations, frequencies and Q probabilities agree. For rs74617384 the risk allele changes from T in ST3 to A in ST4. For rs1474347 it changes from C to A. Verify strand, allele and build in the cohort sources before using either effect. This check does not resolve the discrepancy or fit the original cohorts.

The [UK Biobank study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12443626/) provides pooled results. Using those estimates, the GWAMA association calculation gave compatible negative log10 probabilities for 23,454 quantitative and 5,220 binary rows under the following assumptions.

* Vary the printed effect, SE and negative log10 P independently by half a unit in the sixth decimal place. For odds ratios, convert the lower limit inferred from the printed OR and SE to a log-scale SE. Allow a conservative range because the same OR contributes to both terms.
* Treat the 70 entries marked `>300` as lower bounds only. For the other rows compare ranges for overlap. The median finite absolute differences at the printed estimates were 0.000648 for quantitative outcomes and 0.0000866 for binary outcomes.
* These checks evaluate the association calculation on each pooled estimate. They cannot recover cohort weights or between-study variance.

To repeat the two comparisons, install openpyxl in an authorized Python environment, use a JDK with Java source-file support and place the two unmodified workbooks identified by `published.sources` in the results file in `article-files`. The script checks the SHA-256 digests before reading any tables. It saves the comparison by row and reports unresolved allele conflicts. If the workbooks or openpyxl are unavailable, skip this check.

```sh
python -B tools/literature/gwama_native/published.py --source article-files --java java --jar omicsmatic.jar --out paper-check
```
