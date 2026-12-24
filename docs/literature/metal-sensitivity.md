# METAL cohort exclusions and leave-one-out analysis

Use `metal-native --cohorts` to pool multiple traits or strata in one invocation, repeat a fit without specific cohorts, or leave out each cohort in turn. Each fit starts with the retained summary files. Java recalculates allele alignment, weights, heterogeneity, genomic control and any requested overlap correction. No R or METAL installation is required for analysis.

**Check participant overlap before using a held-out result.** A file can contain several biobanks. Removing the file named UKB still leaves UK Biobank participants in any other input that includes them. Verify the contributing cohorts in every summary, including previously pooled files. Use the appropriate independent or overlap model for the remaining inputs.

## Reproduce a small example

Save the following tab-separated files in one directory. The three study tables follow the [native input format](metal-native.md). Each file describes one cohort and one test. The first two correspond to the [archived example](metal-workflow-development/README.md). The third is a synthetic additional cohort.

`0000.tsv`

```tsv
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
M1	A	C	.2	-	100	.1	-	+
M2	C	G	-.1	-	100	.2	-	+
```

`0001.tsv`

```tsv
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
M1	C	A	-.3	-	200	.2	-	+
M3	G	T	.1	-	200	.2	-	+
```

`extra.tsv`

```tsv
MARKER	ALLELE1	ALLELE2	EFFECT	PVALUE	N	STDERR	FREQ	STRAND
M1	A	C	0.013	-	100	.1	-	+
M2	C	G	0.026	-	100	.2	-	+
```

`cohorts.tsv`

```tsv
analysis	cohort	file	gc
stderr-basic	A	0000.tsv	off
stderr-basic	extra	extra.tsv	off
stderr-basic	B	0001.tsv	off
```

`exclude.tsv`

```tsv
analysis	panel	exclude
stderr-basic	original	extra
```

Replace `omicsmatic.jar` with the packaged JAR. Choose one of the following commands. The first refits A and B after pooling all three studies. The second runs all three single omissions. The last pools the full roster alone.

```sh
java -jar omicsmatic.jar metal-native --scheme stderr --cohorts cohorts.tsv --exclusions exclude.tsv --out restricted
java -jar omicsmatic.jar metal-native --scheme stderr --cohorts cohorts.tsv --leave-one-out true --out sensitivity
java -jar omicsmatic.jar metal-native --scheme stderr --cohorts cohorts.tsv --out pooled
```

In `restricted/analysis-1/panel-1/comparison.tsv`, the M1 effect changes from 0.128 to 0.220, a difference of +0.092. B's effect becomes +0.3 after alignment to A. The restricted Q is 0.2. Check M2's palindromic alleles against the study records before drawing a biological conclusion.

## Design a batch

* Use the exact UTF-8 TSV header `analysis cohort file` or add `gc` as the fourth column, with tabs between fields. Relative paths resolve beside the roster. Use unique cohort names within each analysis. A file can participate in separate analyses. A repeated file in one analysis is rejected. Analysis, cohort and panel names are case sensitive. Avoid blanks, commas, quotes, whitespace and the reserved hyphen. Reserve `full` for the baseline panel.
* Give every phenotype, ancestry or sex stratum its own analysis name. Its membership and order follow the input rows even if analyses are interleaved. Keep the same scheme across the batch. Use separate batches when method settings differ. For `samplesize`, provide a positive two-sided `PVALUE` in (0, 1], a separate signed `EFFECT` and either `N` or both `CASES` and `CONTROLS` as described in the [weighting guide](metal-native.md#choose-inputs-and-weights).
* To omit several contributing cohorts together, add one row per cohort with the same analysis and panel names in the exclusion file. An analysis without an exclusion receives only its full fit. All restricted fits need at least one remaining cohort. Leave-one-out mode requires at least two per analysis.
* Use one shared `--gc` or a separate `gc` column containing `off`, `auto` or a positive value per cohort. Per-cohort settings follow names when positions change. `--post-gc auto` estimates control again on each fit's METAL-rounded primary values. Use only representative marker sets for automatic control.
* `--overlap on` requires `--scheme samplesize` and at least two input studies per full analysis. Optionally set `--z-cutoff`. The [overlap fit](metal-native.md#account-for-shared-participants) is sequential. Preserve input order. Inspect each fit's `overlap.tsv` for sparse bins, marker counts and estimated correlations. If one cohort remains, the program reports a single-cohort estimate without fitting overlap. If two or more remain with no shared markers, it rejects the batch.
* Pair `--frequency-map FILE` with `--frequency-cohort NAME` to fill missing effect-allele frequencies. Use `--singleton-cohort NAME` to filter markers unique to that study from a separate `downstream.tsv`. Named roles must exist in each full analysis. A restricted fit omitting the named cohort skips the corresponding step with a warning. Study-specific QC rules still require [separate checks](metal-eligibility.md), including updated sample-size denominators after exclusions.

## Read the output

Start with `runs.tsv`. It maps analysis and panel names to numbered directories. Check retained positions, cohort names, actual file paths, hashes and control settings in `membership.tsv` before sharing results. These files and the manifest can contain private local paths.

Each directory contains the ordinary `primary.tsv`, `control.tsv` and any requested secondary tables. The direction characters correspond to the **retained** roster for that fit. `comparison.tsv` in each restricted directory compares every full-fit marker before post-control or singleton filtering.

* Deltas are restricted minus full. A more negative `delta_log10P` means a smaller P. Only inverse-variance pooling provides effect deltas. `sign_change` requires strictly opposite signs of Z. Q and I² require more than one contributor for interpretation.
* A marker present only in excluded studies has status `OMITTED_ONLY`, zero retained cohorts and `NA` for the restricted result. It contributes no inferred zero effect.
* A strand complement can change the displayed allele labels if the first contributing file changes. The comparison uses the full fit's allele names and compares the internally aligned effects. Review `strand_complements` and any palindromic markers.
* The full and restricted summaries share observations. The deltas are descriptive. Subtracting independent test statistics or treating estimates as independent would give misleading uncertainty.

**Review warnings even on success.** Exit 3 (SKIP3) means a file is missing or inaccessible. Restore it or skip the batch. Exit 2 (FAIL2) means check the named roster, exclusions, weights or study inputs. A failed or skipped fit prevents publication of the whole batch. Inspect `WARNINGS.md` and `analysis-status.json` if created. Retry with a new output directory. Disk output and study reads grow with the number of refits. Use named exclusions for large inputs when only specific reruns are needed.

## Study designs and limits

These are examples of where the workflow fits. The [source checks](metal-sensitivity/RESULTS.json) record the article versions and the limits of each mapping.

| Study | Relevant analysis | What must be verified |
| --- | --- | --- |
| [P077](https://doi.org/10.1038/s41588-025-02397-7) | Aortic-stenosis outcome without UK Biobank, before MTAG | Effective sample sizes, input overlap and whether any other file still includes the excluded sample |
| [P090](https://doi.org/10.1038/s41588-024-01952-y) | Dilated cardiomyopathy GWAS for scoring without UK Biobank | The subsequent MTAG analysis is separate |
| [P125](https://doi.org/10.1038/s41588-025-02396-8) | Broad and onset-specific depression GWAS and leave-one-out inputs for scoring | Confirm the exact scoring roster. The score associations used metafor |
| [P136](https://doi.org/10.1038/s41588-024-01913-5) | Quantitative phenotypes and sex-specific chromosome X results | Check the available cohorts per trait and the sex-specific tests |
| [P150](https://doi.org/10.1038/s41588-024-01933-1) | Restricted type 2 diabetes fit with FinnGen and MVP | Confirm the original weighting option. Do not infer the same exclusions for hypertension |
| [P162](https://doi.org/10.1038/s41588-026-02704-w) | Ancestry and sex strata | Apply the study's sample-coverage denominator separately to each stratum |
| [R035](https://doi.org/10.1038/s41586-025-08771-z) | Osteoarthritis analyses by phenotype and ancestry, excluding UK Biobank datasets for plasma pQTL comparison | Confirm every excluded input before colocalization |

## Validate a package

The [comparison](../../tools/literature/metal_sensitivity/verify.py) adds a synthetic middle cohort, removes it and checks the resulting fits against 15 archived METAL 2020-05-05 runs. [Independent R calculations](../../tools/literature/metal_sensitivity/compare.R) check 24 additional synthetic fits across both schemes. They include missing markers, sign changes and allele swaps. These checks do not establish replication of any paper.

Three checks need attention. In both overlap checks Java estimated 0.16584998155 versus the original printed 0.1658499849. The difference is below the 10⁻⁶ optimizer tolerance but exceeds the last displayed digit. For G845 in the automatic sample-size example, the full-precision log heterogeneity P rounds to −0.5472 and the historical comparison column rounds to the original −0.5471. In the 2,000-marker frequency example, overlap-adjusted frequencies fall below the minimum observed frequency because of the original weighting denominator. Check these values against cohort data before downstream use.

Run from the repository root. The numerical verifier needs Python 3.11 or later and base R. If either is unavailable and installation is disallowed, skip validation and keep the run unverified. For the [article verifier](../../tools/literature/metal_sensitivity/studies.py), save the versioned XML files listed in the results as `P077.xml`, `P090.xml`, `P125.xml`, `P136.xml`, `P150.xml`, `P162.xml` and `R035.xml`.

```sh
python -B tools/literature/metal_sensitivity/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --out new-check
python -B tools/literature/metal_sensitivity/studies.py --source article-xml
```
