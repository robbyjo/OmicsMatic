# SingleM percentages for the Microflora Danica atlas

[P054](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) used SingleM 0.18.0 for two questions. How much of a sample is represented by the assembled genomes? How much of its coverage is assigned at species level? These commands implement the numerical steps in Java. They require prepared tables. The earlier 1.0.0beta7 sample selection, sequence matching and raw profiling remain outside this implementation.

## Before using results

**Inspect `WARNINGS.md` and `analysis-status.json` every time.** Exit 3 (**SKIP3**) means an input is unavailable. Restore the required table and repeat. Exit 2 (**FAIL2**) means the operation failed. Check column names, sample identifiers and the indicated row. Use a new output folder for each attempt. A failed analysis leaves no partial numeric reports. For **NO_RESULT**, exit 0, inspect coverage and filters before using any rows. An undefined percentage is never evidence of zero recovery. Each successful run records SHA-256 hashes in `manifest.yaml`. Java needs no separate SingleM installation for these commands.

## Community recovery

```sh
java -jar omicsmatic-0.4.1.jar singlem appraise --markers docs/literature/singlem/markers.tsv --counts counts.tsv --out appraisal
java -jar omicsmatic-0.4.1.jar singlem recovery --appraisal appraisal/appraisal.tsv --out recovery
```

Use tab-separated UTF-8 files, plain or gzip. The [marker panel](singlem/markers.tsv) gives the ordered marker and domain pairs from the authors’ GTDB R220 reference with the study genomes. Use the complete panel corresponding to your own counts. Keep both rows for markers targeting both domains. The first occurrence of a marker sets its order. The counts header is `sample`, `marker`, `taxonomy`, `coverage`, `status`. Use exact marker names, a lineage starting with `Root; d__`, finite nonnegative coverage and the prior assignment `binned` or `not_found`. Reserve `average` and `total` for summary rows.

The appraisal omits root-only, empty and off-target assignments. Within each sample, domain and assignment group it sums each marker’s coverage, fills absent targets with zero, trims the bottom and top 10% and rounds the mean to the nearest integer with ties to even. It reports domain totals and averages separately. A domain with no rounded coverage displays 0.0 and does not contribute to its average percentage. An empty mean is `nan`.

To use the authors’ [Zenodo data](https://zenodo.org/records/17162544), start directly at `recovery` with `merged_singlem_appraise.txt`. Supply one row per domain per sample with header `sample`, `domain`, `num_binned`, `num_not_found`, `percent_binned`. The last column must match the one-decimal SingleM output. The optional domain summary rows are excluded. In `recovery.tsv`, `prokaryotic_cov` is 100 times the sum of both binned counts divided by the sum of all four counts. A zero denominator gives `NaN`. The mean, median and sample standard deviation in `summary.tsv` use only defined sample percentages, before joining habitat metadata.

## Known species

```sh
java -jar omicsmatic-0.4.1.jar singlem known --profiles merged.singlem.condensed_otu_gtdbr220.csv --samples samples.tsv --out known
```

Supply absolute coverage. Use the wide tab-separated matrix with `Lineage` first and one sample per remaining column, or a long table with `sample`, `coverage`, `taxonomy`, one contiguous block per sample. Each lineage must occur once per sample. The sample sheet must contain `flat_name` and integer `after_total_bases`. Check that identifiers match exactly. Keep the original and expanded reference matrices in separate runs.

In `fractions.tsv`, `species_annotation` divides coverage on rows containing the literal text `s__` by total coverage and multiplies by 100. The separate `speciesfrac` rounds each lineage percentage to eight decimal places before summation. The literal rule includes empty species annotations and triggers a warning. Samples need coverage of at least 50 and at least one billion bases after filtering. Inspect `retained` for exclusions, including unmatched identifiers. `summary.tsv` distinguishes the ratio of pooled coverage from the mean of the retained samples’ unrounded percentages.

## Validation and limits

The [release](https://github.com/wwood/singlem/releases/tag/v0.18.0) reports a trimmed mean for each group. The Java calculation drops the integer part of 10% of the targets from each end. The [numeric oracle](singlem/oracle.py) loads selected unchanged Python definitions from the hash-checked 0.18.0 wheel. It supplies test records in place of sequence inputs. Seven cases, including the actual ordered panel, produced 48 byte-matched appraisal rows across sample and summary records. The panel contains 24 archaeal, 22 bacterial and 13 shared markers. The tests compare the Python and Java arithmetic on those inputs. For extreme values or rounding boundaries, differences in floating-point summation across Python and NumPy versions remain possible.

The [authors’ scripts](https://github.com/cmc-aau/mfd_novelty_section/tree/117932f4c9f77a1f4d0b77c61a55d0fa4c6f9b49/scripts) give the arithmetic and filters. Scripts 00 and 01 define the two species fractions. Script 02 combines domains. Those scripts describe an earlier analysis. We used the released R220 matrices and the [May 2025 laboratory metadata](https://github.com/cmc-aau/mfd_metadata/blob/b1b17d4b4e8e289c4380d878c8bf1516eb107791/data/metadata/general/2025-05-26_MFD_laboratory_metadata_new_cols_only.tsv). To prepare the sample sheet, use each nonempty `internal_name` without its final `.fastq.gz` and the corresponding `after_total_bases`. Preserve compound IDs. Of 10,875 records, 191 lack an internal name.

**Metadata warning.** Compared by field barcode, [Supplementary Data 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823411.1/41586_2025_9794_MOESM8_ESM.csv) has seven rows with shifted laboratory fields and one additional missing identifier encoded as NULL. The verifier lists those discrepancies. For two matching IDs, the read-fraction table's metagenome size also differs from the laboratory base count. We use the laboratory field consistently. Each matrix has 69 profiles without metadata and 195 metadata entries without profiles. No ID was imputed.

| Prepared table | Samples | Included in summary | Computed percentages |
| --- | ---: | ---: | --- |
| Bin-only appraisal | 10,678 | 10,538 | Median recovery 11.5248%, mean 14.8894% |
| R220 coverage | 10,558 | 10,048 | Pooled 4.9713%, mean 4.4482% |
| R220 with study genomes | 10,558 | 10,048 | Pooled 13.4957%, mean 12.9426% |

The 140 undefined recovery percentages remain in the sample table. [Independent R checks](singlem/study.R) compared both complete matrices and the appraisal table. All defined sample percentages agreed within 0.0000000001 percentage points. These are whole-table summaries under the stated rules. The paper also applied habitat groupings. No raw profiling or figure reproduction was evaluated.

### Repeat the checks

Use the inputs identified by URL, byte count and SHA-256 in [sources.json](singlem/sources.json). The archive and derived marker table are credited to T. B. N. Jensen and colleagues, [Microflora Danica](https://doi.org/10.5281/zenodo.17162544), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Only marker basenames and domain labels were transcribed in package order. The verifier checks each against the archive. Use Python 3.11 or later with NumPy, Java 17 or later and R with data.table. These dependencies apply only to the comparison. Give absolute paths to the executables. Allow several GB of memory for R and temporary space for both matrices.

```sh
python -I -B docs/literature/singlem/verify.py --java /path/to/java --jar omicsmatic-0.4.1.jar \
  --rscript /path/to/Rscript --wheel singlem-0.18.0-py3-none-any.whl --archive SingleM.tar.gz \
  --laboratory 2025-05-26_MFD_laboratory_metadata_new_cols_only.tsv \
  --supplement 41586_2025_9794_MOESM8_ESM.csv --out singlem-check.json
```

If a comparison dependency is unavailable, skip validation until it is installed. A successful check writes the JSON report after all controls pass. In `r_comparison`, recovery records show sample and undefined counts followed by maximum absolute errors for individual values and summaries. Each matrix record gives sample, lineage, species-lineage and retained counts, then maximum absolute errors for total coverage, species coverage, direct percentage, rounded percentage sum and summary statistics.
