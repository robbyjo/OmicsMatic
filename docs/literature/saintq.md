# SAINTq fragment scores and strict BFDR selection

[Study P029](https://doi.org/10.1038/s41586-025-09834-x) used SAINTq to score protein interactions with fragment-level measurements. The two operations here support an already prepared intensity matrix or a table of reported probabilities. The study used a strict Bayesian false discovery rate (BFDR) cutoff of 0.0025. Its subsequent MaxLGQ abundance comparisons use separate measurements.

## Usage

```sh
java -jar omicsmatic.jar saintq score --matrix fragments.tsv --executable /path/to/saintq --out scored
java -jar omicsmatic.jar saintq select --scores scored/scores.tsv --bfdr 0.0025 --out filtered
```

Use the actual JAR name and new output directories. For score, download the [original SAINTq v0.0.4 release](https://downloads.sourceforge.net/project/saint-apms/saintq_v0.0.4.tar.gz) where permitted. The archive SHA-256 is `4740a4efc63e25abeef991147b19f0f09c0241ce6491981dd5323bed24b4871d`. Supply the extracted binaries/saintq.exe (Windows, tested) or binaries/saintq (Linux x64, pinned but untested here). The adapter accepts only those exact release builds. Default timeout is 900 seconds. Set `--timeout` in seconds to change it.

Use the unquoted, tab-delimited layout from the release MSPLIT fragment example. Rows one and two begin with three empty fields. Then give one field per sample.

1. Give the role C for controls or T for tests.
2. Give the bait name. Use a single role per bait and keep replicates together.
3. Give Protein, Peptide, Fragment and unique sample names.
4. Supply those three identifiers followed by nonnegative decimal intensities. Empty intensities are allowed. Each sample must have at least one positive measurement. Preserve repeated measurements in their source order.

The adapter copies the measured matrix unchanged, uses the release fragment example settings, checks every protein–test bait pair, and retains the original scores.tsv, params.txt and saintq.log. Control normalization is off. The control and replicate compression parameters are 100 each. The minimum counts for peptide and fragment selection are both 3 with best proportions of 0.5. The study does not establish this exact parameter file or release. Prepare the measurements separately and check their quality filters before scoring. Raw acquisition processing and the study's downstream abundance tests are outside these operations.

Select requires a tab-separated header with Bait, Prey, AvgP and BFDR. Use one row per pair and finite probabilities from zero through one. Both commands write selected.tsv with the full columns in source order. The comparison is strictly less than the cutoff, using the supplied precision. Zero passing rows give a header and a warning.

**SKIP3** means restore the indicated file or install the release if permitted. Use select alone when existing scores are available. **FAIL2** means verify the executable checksum, matrix, identifiers, probabilities and timeout. Review WARNINGS.md and analysis-status.json and use a fresh output directory. Failed analyses publish no score tables.

## Reproduction and limits

Save the archive as saintq.tgz and [Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC7618714.1/EMS212253-supplement-Supplementary_Table_2.xlsx) as p029.xlsx in a local source directory. With Python 3.11 or later and openpyxl, run the [comparison](saintq/verify.py).

```sh
python -B docs/literature/saintq/verify.py --source inputs --java /path/to/java --jar omicsmatic.jar --work new-check --receipt comparison.json
```

* On the release example with 38,409 measurement rows and nine samples, wrapped and direct Windows runs produced identical score bytes for 2,460 pairs. Compared with the score file shipped in the archive, all pair identifiers and counts matched. Of 164 rows with differences, 72 AvgP values changed by at most 0.0001 and 107 BFDR values by at most 0.0005. The two files selected the same 169 pairs at the default cutoff. Review borderline values when changing builds.
* The second worksheet gives 2,866 published SAINTq scores. Selection retained all 194 rows below the cutoff and excluded two ties. The verifier supplies the common bait label and preserves each reported protein label. The next worksheet has 194 rows, with just 122 labels in common by exact text. Equal counts alone cannot justify matching those rows. No aliases are inferred. This comparison tests selection of published scores, without rescoring the original experiment.
