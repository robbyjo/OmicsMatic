# Legacy MuTect evidence review for R006

[R006](https://doi.org/10.1038/s41588-024-01929-x) used MuTect for single nucleotide changes in an 80-gene human leukemia panel. Its [supplementary methods, PDF pages 10–11](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10) describe separate roles for VarScan on indels and MuTect2 on exomes. Reference 24 on PDF page 16 identifies [Cibulskis et al. (2013)](https://doi.org/10.1038/nbt.2514). The authors give no version for legacy MuTect.

These two Java operations review existing numerical measurements and the original method paper’s sensitivity matrix. They do not handle sequence files, identify new candidates, assign clinical status or execute the original program. The implementation follows the mathematical publication. The [legacy 1.1.6 license](https://github.com/broadinstitute/mutect/blob/6fe4f4c34424ec1d390263c91abf53af4765fa22/mutect.LICENSE.TXT) requires an academic agreement for downloading the program. This comparison used no licensed source or runtime.

## Warnings and required actions

- **SKIP3** means the input is unavailable. Restore the requested local table. If it is unavailable, leave this analysis skipped.
- **FAIL2** means the data, options or calculation failed validation. Read `WARNINGS.md` and `analysis-status.json`, correct the identified problem and retry in a new output directory. On either status the command withholds all result tables.
- **Review warnings on success.** The panel score describes the paper’s likelihood model. R006 did not publish the underlying panel quality histograms or the per-observation log ratios. The sensitivity benchmark has a documented discrepancy between the method text and the released numbers. Check both columns before interpreting it.

Use the installed JAR filename, a UTF-8 tab-separated file with a header and a new output directory. Both operations also accept a gzip-compressed table. The Java commands require no additional installations.

## Review existing anonymous human panel counts

```sh
java -jar omicsmatic.jar mutect panel --input evidence.tsv --out panel-review
```

Each row represents an existing anonymous comparison. Supply exactly the following columns. Header order is flexible.

| Columns | Values |
| --- | --- |
| `id` | Unique anonymous identifier of 1 to 80 characters. Use letters, digits, underscores, dots or hyphens and begin with a letter, digit or underscore. Reserve NA for missing flags. |
| `quality` | Comma-separated vector of distinct integer quality levels from 1 to 93. A single level is valid. |
| `ref_plus`, `ref_minus`, `alt_plus`, `alt_minus`, `other_plus`, `other_minus` | Six aligned count vectors in the supplied quality order. Each count is a nonnegative integer of at most nine digits. Total count must be positive. |
| `amplicons`, `below15` | Number of gene-level units assessed and number with fewer than 15 observations. Enter integer values up to nine digits. The denominator must be positive. |
| `nonsynonymous`, `in_1000g`, `common_dbsnp142` | Existing annotation and population flags. |
| `low_quality_region`, `universal_with_controls`, `noisy_sample` | Existing region, control and sample review flags. |
| `gnomad_excluded`, `visual_excluded` | Decisions from separate population-frequency curation and visual inspection. Use NA when unavailable. |

Use 1 for true, 0 for false and NA for unresolved flags. Supply the gnomAD decision from the actual reviewed data. The wording of the second filter on PDF page 11 alone does not establish a reliable general population rule.

### Interpreting panel.tsv

The observed fraction `f` is support divided by the total across all six count vectors. For quality level `q`, let `e = 10^(-q/10)`, `c = 1−e` and `w = e/3`. Let R and A denote the reference and index counts in this stratum across both directions. The tumor log likelihood ratio sums

```text
R log10(((1−f)c + fw) / c) + A log10((fc + (1−f)w) / w)
```

over the supplied strata. Other counts contribute to the total and cancel in the ratio. This is the unadjusted tumor comparison in the original [Online Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC3833702/). It uses the supplied index class and observed fraction. There is no maximization over other classes, normal comparison, contamination adjustment or individual likelihood cutoff in this review.

The independent `review` field checks the R006 criteria. A gene is unevaluable when at least 85% of its units are below 15. A row fails the numerical review below 15 observations, below 2% support or with positive support confined to one direction when both directions were observed. A false nonsynonymous flag or any other true exclusion flag adds a reason. Gene-level insufficiency takes precedence, followed by definite exclusions and then unresolved flags. The columns `reasons` and `unresolved` retain all applicable entries. The state `retained_for_review` is provisional. MuCor integration, clinical annotations, gene-specific exceptions and human review remain outside the calculation.

## Reconcile the published sensitivity matrix

```sh
java -jar omicsmatic.jar mutect benchmark --input table1.tsv --out table-review
```

Use the [original method’s Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC3833702.1/NIHMS438372-supplement-1.xlsx). Supply one row per distinct table cell with exactly three fields. The `depth` is a multiple of ten from 10 through 500. The `fraction` is one of the 14 column coordinates, 0.01 through 0.05 by 0.01 and 0.10 through 0.50 by 0.05. The `reported` value is the published sensitivity from zero through one. Use full spreadsheet precision.

The benchmark fixes Q35 and the 6.3 log ratio in the original paper. For each depth, it evaluates the binomial upper tail at the first qualifying count. `uniform` uses success probability `f(1−e) + (1−f)e/3` from the uniform substitution model. `worst_case` uses `f(1−e) + (1−f)e` from the paper’s final sensitivity equation. Differences in `benchmark.tsv` subtract the supplied value. Agreement uses absolute tolerance 10⁻¹¹.

**All 700 cells matched the uniform calculation** within 2.56 × 10⁻¹⁵. The worst-case equation matched 355 cells within tolerance and the maximum difference was 0.0180334. Both columns remain available, including where the formulas happen to agree numerically. This comparison describes the historical method benchmark. The reported values are independent of the R006 cohort.

## Verify the calculations

Run [verify.py](mutect/verify.py) with Python 3, NumPy, SciPy and openpyxl. The script uses the pinned files `original.xlsx`, `method.xml` and `methods.pdf` in the source folder or temporarily reads them from public PMC storage. Only the sensitivity sheet is used in the calculation. If dependencies or public metadata access are unavailable, skip this independent comparison and retain the warning.

```sh
python verify.py --source local-folder --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

Direct multiplication of likelihoods with 60-digit decimal arithmetic checked 240 synthetic panel summaries and their review states. Maximum log ratio difference was below 2.85 × 10⁻¹⁴. A separate SciPy calculation checked the worst-case column on 334 interior spreadsheet values where tail inversion was informative. Missing input and duplicate identifiers were also tested. The checks leave the historical program version and individual study measurements unverified.
