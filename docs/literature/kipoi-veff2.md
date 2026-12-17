# P154 · kipoi-veff2 numerical scores

The [P154 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525182/)
describes six principal components from 919 predictions. Rows 4–9 of
[Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM4_ESM.xlsx)
name kipoi-veff2. The [authors' released analysis](https://github.com/PMBio/deeprvat/blob/c60c2c74c8ba0370de96c98dfa85f43fc04f5521/pipelines/annotations/deepSEA.snakefile#L14)
selects `diff`. The exact historical software edition is unspecified.

These Java operations use anonymous, already calculated numerical scores.
The existing DeepRVAT implementation accepts six component columns. The
operations here supply their numerical calculation given fixed axes and
scores. DeepRiPe is a separate analysis. No sequences, genomic files,
individual identifiers, prediction models, model fitting or association
analysis are needed or supported by this command.

## Paired scores

```text
omicsmatic kipoi-veff2 score --input pairs.tsv --out scored
```

Supply UTF-8 tab-separated data with a header, optionally gzip compressed.
Each id and channel pair must be unique. Use anonymous keys of 1–80 ASCII
letters, digits or underscores. Dots and hyphens are allowed after the
first character. `NA` is reserved. Channels are integers from 1 to 919.

```tsv
id	channel	ref	alt
a	1	0.25	0.75
a	2	0.50	0.50
```

`scores.tsv` contains all seven [pinned scalar operations](https://github.com/kipoi/kipoi-veff2/blob/63e42a48b6fd9d8243b9a32aaf187f920cba0c02/kipoi_veff2/scores.py).
It reports the two finite input scores, `diff = alt - ref`, the two
natural log odds `ln(x/(1-x))`, their signed difference `logit`, and
`deepsea_effect = abs(logit) × abs(diff)`. The first example gives a
difference of 0.5 and effect of ln(3). Only `diff` enters the study
projection. The additional transforms provide upstream comparisons.

**Check nonfinite outputs.** The Java implementation follows NumPy
binary64 arithmetic without clipping. Endpoints 0 and 1 produce unbounded
log odds. Equal endpoints can yield NaN even with a zero difference.
Out-of-range finite scores trigger a warning and preserve the difference.
Review `summary.tsv` for rows outside [0,1], at endpoints and with
nonfinite results. Counts can overlap.

## Supplied principal axes

```text
omicsmatic kipoi-veff2 project --input scored/scores.tsv --basis axes.tsv --out projected
```

This operation follows the [fixed numerical projection](https://github.com/PMBio/deeprvat/blob/c60c2c74c8ba0370de96c98dfa85f43fc04f5521/deeprvat/annotations/annotations.py#L742-L806).
Provide one complete contiguous block of 919 rows per key in channel
order. A reduced table with just `id`, `channel`, `diff` also works.
Explicit `NA` in the difference column becomes zero before centering,
with a warning. Missing rows and nonfinite numbers fail validation.

Supply 919 rows of `channel`, `mean`, `sd`, `pc1`, `pc2`, `pc3`,
`pc4`, `pc5`, `pc6` in the same order. Use the original reference
centers and strictly positive scales. Each component is the sum over
channels of `((diff - mean) / sd) × weight`. The Java output
`components.tsv` uses `DeepSEA_PC_1` through `DeepSEA_PC_6`. The
program checks dimensions and ordering. Confirm the basis and score
provenance separately.

## Diagnostics and independent verification

Check `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`.
**SKIP3** indicates a missing file. Restore the file or correct its path.
**FAIL2** indicates an invalid request, malformed table or computation
failure. Discard incomplete results, correct the issue and rerun in a new
directory.

The optional verifier uses Python 3.11+, NumPy and openpyxl. If these
dependencies are unavailable and installation is disallowed, skip this
verification and record which dependency was missing.

```text
python -I -B docs/literature/kipoi-veff2/verify.py --source SOURCE_DIR --java JAVA --jar OMICSMATIC.jar --out NEW.json
```

The verifier reads SHA-256 pinned sources locally or fetches missing
sources in memory. It checks the published component count, Table S3
labels and released score choice. It compares numerical results against
the original scalar functions and the authors’ two matrix expressions
on 11,028 synthetic pairs and 144 component values, including endpoints,
out-of-range scores and explicit missing differences. It also checks
missing files and invalid tables. The projection uses synthetic axes.
No original cohort estimates were reproduced.
