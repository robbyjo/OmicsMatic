# R036 human mitochondrial summary checks

For P144 single-cell data, see [mgatk counts, heteroplasmy and expression associations](mgatk.md).

[Hofmeister et al.](https://doi.org/10.1038/s41586-025-09357-5) describe
using MitoHPC defaults for mtDNA calls for 274,525 phased UK Biobank
participants and their surrogate parents. The
[mtDNA methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12527933/)
do not specify an exact software release. `mitohpc` implements two
independent numerical checks in Java. The quality check uses a pinned
MitoHPC snapshot. Sharing is a subsequent analysis by the study authors
using THORIN. Neither check needs external software at runtime.

Use **anonymous human numerical summaries only**. Supply UTF-8 TSV with
the indicated headers, optionally gzip compressed. Each `id` must be a
unique row key, 1–80 letters (ASCII), digits or underscores with dots and
hyphens allowed after the first character. `NA` is reserved. Counts are
nonnegative integers of at most nine digits. Use unsigned plain decimals
with up to nine integer and sixteen fractional digits and no redundant
leading zeros. Fractions are in [0,1]. Leave out personal identifiers.
There is no processing of raw files, calling, family identification,
parental assignment or clinical interpretation.

## Quality of existing measurements

```text
omicsmatic mitohpc quality --input evidence.tsv --out review
```

Example input with two independent observations

```tsv
id	depth	fraction	minimum	mean	copy_number	discordant_max	numt_max	haplocheck	contamination
q1	50	0.05	100	500	75	1	0	NO	0.0
q2	55	0.97	99	521	50	0	2	YES	0.04
```

`depth` and `fraction` are observation measurements. `minimum` and
`mean` are summary coverage values (integer minimum, mean at least that
large). Supply the copy number estimate and previously computed summary
counts. `discordant_max` is the largest count for any single discordant
haplogroup in the source low-frequency subset. `numt_max` is the largest
count for any single NUMT group in that subset. Zero denotes no observed
group. Supply the original `YES` or `NO` Haplocheck indicator and its
contamination fraction. The program assumes all metrics have been measured.
It uses each row's summaries for all three thresholds. If group counts
differ by threshold, run separate tables and use the matching threshold
from each output. Totals count observations, which may share summaries.

The [defaults](https://github.com/ArkingLab/MitoHPC/blob/fe5a733c4c16a325c016507ab6e3cd1475e18e77/scripts/init.sh#L104-L111),
[depth setting](https://github.com/ArkingLab/MitoHPC/blob/fe5a733c4c16a325c016507ab6e3cd1475e18e77/scripts/filter.sh#L154)
and [fraction logic](https://github.com/ArkingLab/MitoHPC/blob/fe5a733c4c16a325c016507ab6e3cd1475e18e77/scripts/filterVcf.pl#L102-L108)
give three rows per observation in `quality.tsv`. For each percent
`p` in 3, 5 and 10, depth below 50 gives `low-depth`. At sufficient
depth, a fraction below `p/100` gives `below-cutoff`, above `1-p/100`
gives `full` (reported as 1), and the closed interval gives `partial`.
Thus q1 is retained at 3% and 5% and falls below the 10% threshold.

The [six advisory flags](https://github.com/ArkingLab/MitoHPC/blob/fe5a733c4c16a325c016507ab6e3cd1475e18e77/scripts/snpCount.sh#L19-L55)
test minimum below 100, mean below 500, copy number below `300/(p+1)`,
either maximum separately above one, and `YES` with contamination above
`p/100`. Review flagged observations even when retained. This source
snapshot disables automatic exclusion based on these flags.

**Preserve numeric text.** In the pinned Perl code the literal fraction
`0` defaults to 1, while `0.0` falls below every threshold. Literal
`0` for mean bypasses both coverage checks and for copy number bypasses
its check. Decimal `0.0` still triggers the checks. Investigate any
literal-zero warnings before interpreting the results.

## Comparing sharing statistics

```text
omicsmatic mitohpc sharing --input pairs.tsv --reference reference.tsv --out compare
```

Supply a separate 3 by 3 joint count table per anonymous comparison,
with degree 2, 3 or 4 and at least one observation. `nij` counts the
combination of category i on the first side and j on the second after
source recoding, where upstream missing categories become zero. These
counts cannot be reconstructed from the quality report.

```tsv
id	degree	n00	n01	n02	n10	n11	n12	n20	n21	n22
p1	2	2	1	0	1	2	0	0	0	0
```

`sharing.tsv` gives both versions of minor variant sharing (MVS).

* The article's binary dot product divided by the supplied number of
  observations is `n11/total`, or 2/6 for p1. It is undefined here
  (`NA`) if category 2 occurs.
* The [authors' R calculation](https://github.com/RJHFMSTR/THORIN/blob/76ece99787ef1be60cf63857d9fbd7d6d04865b8/pipeline/step3_parental_side_determination/step2_mtDNA/src/mtdna_mvs.R#L55-L88)
  removes joint zeros and returns `1 - different/union`, where
  `different` counts all off-diagonal entries and `union = total - n00`.
  This is 1 − 2/4 for p1. An empty union gives `NA` and a warning.

Omit `--reference` for just the sharing statistics. For the optional
[empirical tail comparison](https://github.com/RJHFMSTR/THORIN/blob/76ece99787ef1be60cf63857d9fbd7d6d04865b8/pipeline/step3_parental_side_determination/step2_mtDNA/src/mtdna_predictions.R#L220-L258),
provide an independent TSV of previously labelled anonymous measurements
with columns `degree`, `side` and `mvs`. Include both `maternal` and
`paternal` for every degree in the reference and cover all input degrees.

Within each degree and side, exclude values strictly outside the range
from Q1 − 5 IQR to Q3 + 5 IQR using R type 7 quartiles. Each side has
total weight one, distributed equally among retained values. For the
THORIN score x, report the maternal fraction of weight at or above x and
the paternal fraction at or below x. An empty tail uses the pooled
endpoint and sets `clipped`. Review `calibration.tsv` for reference sizes
and ranges. The two ratios and their maximum describe this reference
only. The program does not select a best relative or infer relationships.

## Warnings and independent verification

Read `WARNINGS.md`, `analysis-status.json`, `manifest.yaml` and
`summary.tsv` alongside successful outputs. **SKIP3** means a required
file is unavailable. Restore it or correct its path. **FAIL2** means the
request failed, for example duplicate row keys or invalid counts. Fix
the reported problem and use a fresh output directory. Discard results
from unsuccessful runs.

The optional verifier requires Python 3.10+, Perl and Rscript. Supply
`--perl` and `--rscript` for custom locations. If either runtime is
unavailable and installation is disallowed, skip this independent check
and record the missing runtime. It reads pinned files from the supplied
source folder or retrieves missing public sources in memory. It verifies
SHA-256 before evaluating the selected numerical Perl and R expressions
on deterministic synthetic controls.

```text
python -I -B docs/literature/mitohpc/verify.py --source SOURCE_DIR --java JAVA --jar OMICSMATIC.jar --out NEW.json
```

The checks cover 900 threshold decisions, 5,400 flags, 360 sharing
tables, 375 reference values, missing and invalid inputs. The verifier
also checks published second-, third- and fourth-degree counts against
the article XML (19,022, 114,965 and 312,447 comparisons, then 17,625,
95,151 and 204,924 after selection), plus 69,580 above 0.99 and 9,948
supported by multiple relatives. This is a transcription check. No
individual UK Biobank data were used or cohort estimates reproduced.
