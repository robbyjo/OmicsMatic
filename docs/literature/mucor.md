# MuCor aggregation of prepared human mutation calls

[Stiff et al., Nature Genetics, R006](https://doi.org/10.1038/s41588-024-01929-x) used [MuCor](https://doi.org/10.1093/bioinformatics/btw028) as the starting point for integrating targeted AML calls. The [supplementary methods, PDF pages 10–11](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10) describe an 80-gene panel, hg38 calls from MuTect and VarScan, several review steps and separate rules for gene evaluability. The paper does not specify a MuCor version or release its full integration procedure here.

The native Java command implements reporting from prepared, reviewed calls following [MuCor 1.51](https://github.com/blachlylab/mucor/blob/b0afaf108a358995907fe48a7c548113606df16a/setup.py). It assumes one harmonized assembly, consistent alleles and existing sample and feature assignments. Variant calling, VCF interpretation, gene annotation and clinical classification are outside this command.

**Interpretation warning.** Absence of a retained call can reflect inadequate coverage. A matrix zero cannot establish a negative test. The denominator includes every roster sample, including those without a retained call. Review coverage and eligibility separately before interpreting fractions. Do not use these summaries alone for clinical decisions.

## Input and use

Supply two UTF-8, tab-separated tables with a header. Files ending in `.gz` are accepted. Use a new output directory for each run.

* `roster.tsv` contains a `sample` column with one unique ID for every eligible sample. Avoid IDs that equal the matrix keys `feature`, `chr`, `pos`, `ref` or `alt`.
* `calls.tsv` contains one row per source, sample, variant and feature. Use `chr`, `pos` (positive, one-based), `ref`, `alt` (one alternate allele), `vf` (fraction in [0, 1]), `dp` (positive integer depth), `feature`, `sample` and `source`. Optional `effect` and `fc` describe the supplied effect and functional consequence. Blank feature names become `NO_FEATURE`. Empty annotations become `?`. Every sample must be in the roster. Split multiallelic records and harmonize representations before use. Repeated rows contribute repeatedly.

```text
java -jar omicsmatic.jar mucor aggregate --input calls.tsv --samples roster.tsv --out summaries --no-config --no-log
java -jar omicsmatic.jar mucor aggregate --input calls.tsv --samples roster.tsv --profile r006 --out thresholded --no-config --no-log
```

The default `prepared` profile retains every valid input row. The optional `r006` profile applies just two numerical criteria to each row before aggregation, retaining `vf >= 0.02` and `dp >= 15`. Both boundaries are inclusive. The study's annotation, population-frequency review, visual checks, strand and noise filters, controls, sample exclusions, coverage checks and gene-specific assessments remain the user's responsibility. The command cannot infer those from a positive-call table.

## Reports

The [recurrence calculation](https://github.com/blachlylab/mucor/blob/b0afaf108a358995907fe48a7c548113606df16a/mucor.py#L604-L627) counts distinct samples by chromosome, position and alternate allele. This pools different reference alleles or feature assignments sharing that key. `freq` divides the count by the [full roster size](https://github.com/blachlylab/mucor/blob/b0afaf108a358995907fe48a7c548113606df16a/mucor.py#L686). The command warns about mixed reference alleles. Individual variant rows and matrices keep those alleles separate.

The Java reports follow the [upstream summaries and matrices](https://github.com/blachlylab/mucor/blob/b0afaf108a358995907fe48a7c548113606df16a/output.py#L125-L340). Tables use TSV throughout. Ordering and numeric formatting can differ from upstream.

| Table | How to read it |
|---|---|
| `counts.tsv` | Per feature, Hits counts rows, WeightedHits sums fractions, AverageWeight divides the sum by Hits, UniqueHits counts distinct numeric positions only, NumSamples counts distinct samples. |
| `long_variant_details.tsv` | One row per retained observation with the recurrence count and fraction. Use this for lossless inspection of repeated callers. |
| `variant_details.tsv` | One row per chromosome, position, reference, alternate allele and feature. The [collapse rule](https://github.com/blachlylab/mucor/blob/b0afaf108a358995907fe48a7c548113606df16a/output.py#L436) keeps parallel lists of sample, source, fraction and depth in input order. Distinct nonmissing annotations are joined with slashes. |
| `feature_by_sample.tsv` | Retained call rows per feature and observed sample. |
| `feature_and_mutation_by_sample.tsv` | Row counts by feature, allele and observed sample. Two callers for one sample can yield a count of two. |
| `feature_and_mutation_by_sample_vaf.tsv` | [Depth-weighted fraction](https://github.com/blachlylab/mucor/blob/b0afaf108a358995907fe48a7c548113606df16a/output.py#L527) within each sample and variant group, computed as sum(vf × dp) divided by sum(dp). |
| `excluded.tsv` | Additional audit of the optional numerical profile. The first data record is 1. A row can fail both criteria. |

Sample columns include only samples with retained calls, in sorted order. Inspect `WARNINGS.md` for repeated evidence, mixed alleles and excluded samples. A warning about the denominator appears on every successful run.

**SKIP3** means an input file is unavailable. Restore both files. **FAIL2** means the data, profile or options need correction, or no rows survived. Check IDs, fractions, depths, alleles and filters. Review stderr, `analysis-status.json` and `WARNINGS.md`, then retry in a new directory. Failure and skip paths publish no partial tables.

## Independent comparison

Use an existing directory containing unmodified [mucor.py](https://raw.githubusercontent.com/blachlylab/mucor/b0afaf108a358995907fe48a7c548113606df16a/mucor.py) and [output.py](https://raw.githubusercontent.com/blachlylab/mucor/b0afaf108a358995907fe48a7c548113606df16a/output.py) from the [GPL source](https://github.com/blachlylab/mucor/blob/b0afaf108a358995907fe48a7c548113606df16a/LICENSE). The [verifier](mucor/verify.py) checks both SHA-256 digests before executing selected upstream calculation statements. Use Python with pandas 2.3.3 and NumPy 2.4.4 for verification. The Java command has no Python dependency.

```text
python -I -B -X utf8 docs/literature/mucor/verify.py --source reference --java /path/to/java --jar omicsmatic.jar --out mucor-check.json
```

The synthetic fixture has five roster entries and nine observations. Direct checks cover recurrence and frequency, three text reports and the three original matrix calculations before spreadsheet serialization. The numerical profile is applied independently before calling the same reference functions. The two profiles yielded 36 and 24 matched output rows across six tables. The verifier also checks missing files and an unlisted sample. It records upstream pandas future-behaviour warnings and resource warnings from the original text writers. This comparison bypasses the historical command-line runtime, file parsing and Excel serialization. No study patient records were used.
