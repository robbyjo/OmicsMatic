# Leave one variant out of a carrier burden

Use `r-stats lovo` to measure how a fitted association changes when one variant is omitted from a gene mask. One person contributes at most one carrier indicator, even if several variants qualify. Java runs the full mask first, then each omission in mask-file order. Run each trait separately.

**Check callability before running.** This sparse format treats every unlisted sample and variant pair as a negative call. Resolve missing genotypes and select callable subjects and variants upstream. Do not encode no-calls as noncarriers. Use pseudonymous sample IDs and a private working directory.

## Choose the sample rule

| Option | Who contributes after an omission? |
| --- | --- |
| `--omission recode` (default) | All complete cases stay. A carrier of both the omitted variant and another qualifying variant remains positive. A carrier of only the omitted variant becomes negative. |
| `--omission exclude` | All carriers of the omitted variant leave that fit, including people carrying more than one variant. The remaining participants retain their full-mask indicator. |

For example, suppose A and B carry v1, while B and C carry v2. After omitting v1, recoding retains B and C as carriers. Exclusion removes A and B from the sample, leaving C as the only carrier. Compare both when an article does not specify how overlapping carriers were handled.

## Run an analysis

Supply UTF-8 TSV or gzip-compressed TSV. Headers must be unique. Select one response. Covariates are numeric columns, including any polynomial or interaction terms you want in the model. The optional batch column is categorical. An intercept is included. Empty, `NA` and `.` fields in selected model variables remove the subject before any mask is constructed. The sample ID column must be complete and unique.

* `samples.tsv` contains `sample`, the response, adjustment terms and optional batch.
* `masks.tsv` contains `gene`, `mask` and `variant`. Supply one row per distinct membership. A variant may belong to several masks. The names `ALL` and `NA` are reserved.
* `carriers.tsv` contains only `sample` and `variant`, one row per positive call. All identifiers must occur in the corresponding input. Duplicate calls fail. A listed variant with no positive calls repeats the full result.

These examples assume you have already selected the qualifying variants and prepared the covariates. The short example includes two PCs for illustration. Select the appropriate adjustment set for your analysis.

```sh
java -jar omicsmatic.jar r-stats lovo --samples samples.tsv --masks masks.tsv --carriers carriers.tsv --family gaussian --response BMI --covariates age,age2,sex,age_sex,pc1,pc2 --batch batch --omission exclude --out bmi --no-log --no-config
java -jar omicsmatic.jar r-stats lovo --samples samples.tsv --masks masks.tsv --carriers carriers.tsv --family binomial --response T2D --covariates age,age2,sex,age_sex,pc1,pc2 --batch batch --omission recode --out t2d --no-log --no-config
```

Inspect `analysis-status.json`, `WARNINGS.md` and the row-level `status` in `results.tsv`. **SKIP3** means a required file is unavailable. Restore it and retry in a fresh output directory. **FAIL2** means an input or option failed validation. Check the indicated column, keys, missingness, heap or model settings before retrying. If an optional R installation is unavailable, skip the independent R checks. Java execution needs no R installation.

The `ALL` row gives the baseline for each gene and mask. Review `n`, `carriers`, `lost_carriers`, `variant_carriers`, `overlapping_carriers` and, for binary models, `cases` and `carrier_cases`. The omitted variant's frequency in this file reflects the complete-case cohort. `delta_beta` is the change from the full estimate. `log_p` uses natural logarithms. Compare signs, effect sizes and standard errors alongside the two-sided P values. The rows share data and are statistically dependent.

* Gaussian identity fits report a carrier mean contrast, t statistic and residual degrees of freedom. Batch centering and a thin SVD define the nuisance subspace. For exclusions the solver updates the restricted projection using the removed rows. It rebuilds the design directly near rank loss or severe cancellation. `OK_REDUNDANT` uses numerical rank. Review the adjustment columns.
* Binomial logit fits require 0/1 outcomes and report log odds ratios and Wald z statistics. Each changed indicator or sample gets a new iteratively reweighted regression. The final working fit supplies the standard error. The code detects empty carrier-by-outcome cells and flags boundary probabilities and nonconvergence. These checks cannot rule out every form of separation among multiple covariates. Review sparse cells. This is an ordinary GLM without Firth correction. For large cohorts, budget memory for dense working arrays and allow time for each refit.
* A constant carrier indicator, invalid variance, separation or failed fit can leave `NA` statistics. Read the reason in `status`. A successful file-level exit can include unavailable estimates.

## What R009 establishes

[Zhao et al., Nature Genetics (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513836/) used BOLT-LMM for discovery and R 4.0.2 generalized linear models for the sensitivity analysis. The reported discovery adjustments include age, squared age, sex, age by sex, 20 PCs and batch. The sensitivity paragraph does not fully specify its fitted design. This command takes prepared memberships and covariates. It does not call variants, construct functional masks, fit a mixed model or recover private UK Biobank records.

[Supplementary Table 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12513836.1/41588_2025_2364_MOESM4_ESM.xlsx) contains 27 full masks and 2,151 omissions. All 921 BMI t statistics and P values imply an integer residual df of **481,110 minus the loss in carrier count**, using the full mask as baseline. Holding df fixed at 481,110 produces 897 differences above 10⁻¹⁰ in absolute log P. The largest is about 2.39 × 10⁻⁶. This numerical pattern supports trying `exclude` for BMI. It cannot identify the original design, the overlap rule or the handling of missing calls. All 1,257 T2D P values agree with two-sided normal tails, which carry no residual df information. The public audit checks published arithmetic only.

## Reproduce the validation

Run this from the repository root with Python 3.10+, an executable JAR and base R. The [R script](../../tools/literature/lovo/reference.R) simulates overlapping variants, nested masks, batch levels, 20 PCs, incomplete rows and a zero-call variant. The [checker](../../tools/literature/lovo/check.py) compares all 72 refits, sample counts, overlap, statistics, log probabilities and effects. It also checks failure and skip behavior. Supply the original workbook for the independent table audit or omit that option for simulated data alone.

```sh
python tools/literature/lovo/check.py --jar omicsmatic.jar --workbook 41588_2025_2364_MOESM4_ESM.xlsx --out validation
```

The [comparison record](lovo/comparison.json) gives the versions, checksums and discrepancies. Check the study-specific source and settings before interpreting a sensitivity estimate.
