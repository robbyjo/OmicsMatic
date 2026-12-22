# Compare four copy-number models across traits

Choose `logistf cnv` for participant data or `logistf cnv-summary` for already fitted models. Both Java commands use [the four encodings in Table 1 of P211](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568757/). Neither requires R. Each tests a single locus across the traits you specify.

**Check eligibility first.** Supply a high-confidence copy-number column for unrelated individuals. Use one row per participant, 1 for a deletion, 2 for copy neutral and 3 for a duplication. Mark uncertain calls as NA. Confirm phenotype alignment and eligibility before analysis. The command assumes you performed copy-number calling and quality control.

| Model | One copy | Two copies | Three copies |
| --- | ---: | ---: | ---: |
| M, mirror | −1 | 0 | 1 |
| U, U-shaped | 1 | 0 | 1 |
| DEL, deletion only | 1 | 0 | excluded |
| DUP, duplication only | excluded | 0 | 1 |

A positive M coefficient means the fitted outcome increases with copy number. A U coefficient compares carriers of either change with the copy-neutral group. DEL and DUP each compare one carrier group with copy-neutral individuals. **Do not count the opposite carrier group as controls.** Check the model-specific sample sizes in `models.tsv`.

## Fit participant-level designs

Use tab-separated data with distinct headers. Plain text and gzip are supported. Specify at least one comma-separated outcome list. The default copy-number column is `cn`. Override it with `--copy-number NAME`. Omit the intercept. Use 0 and 1 for binary outcomes. Supply numeric covariates, expanding categorical variables into indicators first. Use NA or empty cells for missing values. Eligibility follows the selected outcome, its covariates, the call and the model. Extra columns are ignored.

This example uses the small synthetic control generated below. The cohort-wide denominator of 117 demonstrates how to analyze a subset without resetting the study's threshold.

```sh
java -jar omicsmatic.jar logistf cnv --input controls/design.tsv --binary disease,rare --binary-covariates a,b --quantitative height,mass --trait-count 117 --out fitted --no-config --no-log
```

The control selects U for disease, M for rare and height, and DUP for mass. Five rows lack calls and 12 additional trait-observation pairs lack outcomes or covariates. The warning is expected on this fixture. One carrier group has no cases in the rare trait.

- **Binary traits** use Firth logistic regression. The estimate is a log odds coefficient. The same-design penalized likelihood-ratio test fixes that coefficient at zero. The 95% confidence limits invert this test. Reported SEs use the leverage-augmented information from the 1.26.0 comparison, with weights `p(1−p)(1+h)` for fitted probability p and leverage h. The existing [fixed-model command](LOGISTF.md) reports ordinary Fisher SEs.
- **Quantitative traits** use ordinary least squares with a two-sided Student t test and the study's estimate ± 1.96 SE limits. Use `--quantitative-covariates` to include named adjustment columns in the fit. The authors first applied an inverse-normal transformation, then adjusted for age, age squared, batch, 40 PCs and sex where applicable. Supply their prepared quantitative traits without repeating those adjustments. Including covariates directly can give a different estimate.
- **Covariate sets** apply to a whole family in a run. P211 included age, array and 40 PCs plus sex where appropriate in its binary models. Run sex-specific traits separately with the correct sample and covariates and keep the full denominator. Neither the PCs nor the covariate encodings can be inferred from the published table.

## Select from summary estimates

Use one row per trait and model. The required TSV columns are `trait`, `family` (binary or quantitative), `model` (M, U, DEL or DUP), `estimate`, `std_error`, `lower95`, `upper95` and `p_value`. Each trait must have all four models and one family. Use comparable effect scales and full-precision P values. The study audit below produces the example input.

```sh
java -jar omicsmatic.jar logistf cnv-summary --input paper/input.tsv --out ranked --no-config --no-log
```

Both commands write `models.tsv` with all estimates and `selected.tsv` with the smallest P per trait. The summary route carries forward the supplied estimates and leaves sample and case counts as NA. The two flags use inclusive thresholds. With N traits, `significant` uses 0.05/N and `strict_significant` uses 0.05/(4N). By default N counts the supplied traits. Set `--trait-count` to the full number tested when using a subset. The minimum P is a selection statistic. It does not account for the four correlated tests. The stricter flag is a sensitivity analysis.

**Warnings and failures.** Review stderr, `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`. Ties are shown in `tied_models`, with the first of M, U, DEL, DUP displayed for consistency. There is no unique best model in a tie. For supplied zero P values recover greater precision before interpreting the ranking. Native fits use log tails to distinguish underflow. Exit 3 indicates a missing input. Restore the file before retrying. Exit 2 indicates a problem such as invalid coding, insufficient complete observations, rank deficiency or an unestimable model. Correct the input and retry in a new output directory. A failed fit withholds the tables for the entire run so an incomplete set cannot produce a winner.

## Check the published results

Save the unmodified [AJHG workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568757.1/mmc2.xlsx) as `P211.xlsx`. From the repository root, with Python 3.11+ and an executable JAR named `omicsmatic.jar`, run the following command.

```sh
python3 -B tools/literature/cnv_models/paper.py --workbook P211.xlsx --jar omicsmatic.jar --out paper
```

The audit verifies the source hash, extracts all S1 estimates, runs the Java summary command and independently checks the effects, intervals, probabilities, selected models and thresholds. [Recorded results](P211-RESULTS.json) agree with the S5 and S6 primary trait lists. Of 115 identical names in S1 and S3, all 115 dosage labels agree. The audit leaves S1's `bilirubin_disease` and `mineral` separate from S3's `bilirubin_disorder` and `mineral_disorder`.

| Outcome | Traits | Estimates | Primary | Stricter |
| --- | ---: | ---: | ---: | ---: |
| Binary | 60 | 240 | 16 | 14 |
| Quantitative | 57 | 228 | 30 | 27 |
| Total | 117 | 468 | 46 | 41 |

HDL, WHRadjBMI, heart_rate, T1D and depression pass only the primary threshold. This check validates selection from published results. Re-estimating the associations requires authorized UK Biobank data and the original cohort definitions and preprocessing.

## Check the numerical fits

Use the [original CRAN logistf 1.26.0 source](https://cran.r-project.org/src/contrib/Archive/logistf/logistf_1.26.0.tar.gz), SHA-256 `f916e568c8c64fc48695c72214439267c02310c6c68d3ffea5708ec00e80190b`. In the private R 4.6.2 build we linked the same three [pinned Netlib LINPACK routines](../logistf/SELECTION.md) with PKG_LIBS, changing the package filename to `logistf_1.26.0.tar.gz`. Use a clean private library. Skip the original comparison when the required version cannot be installed. The script checks the exact version.

```sh
mkdir controls
(cd controls && Rscript --vanilla ../tools/literature/cnv_models/reference.R)
python3 -B tools/literature/cnv_models/verify.py --jar omicsmatic.jar --controls controls --out comparison
```

The R control uses `plconf=2` with iteration limit 100 and step limit 10. Java uses the project's scaled Firth solver with tighter convergence checks. On the 16 synthetic fits both engines agreed on all sample and case counts and all four winners. Maximum absolute binary differences were below 2.82 × 10⁻⁷ for coefficients, 3.76 × 10⁻⁶ for SEs, 3.43 × 10⁻¹¹ for interval endpoints and 3.59 × 10⁻¹⁴ for P values. Quantitative differences from R lm were below 3.22 × 10⁻¹⁵. These bounds apply only to these controls.

## Check a larger covariate set

The optional check below simulates 960 participants with age, sex, array and 40 numeric PC columns. It compares all four binary models before and after centering and scaling age and reordering, reversing signs and rescaling the PC columns. The adjusted CNV effects should agree because these changes preserve the covariate space. Both designs selected DEL. The largest absolute P-value change was below 8.42 × 10⁻¹³. This checks numerical stability on a simulated design of the same width as the study.

```sh
python3 -B tools/literature/cnv_models/covariates.py --jar omicsmatic.jar --output covariates.json
```
