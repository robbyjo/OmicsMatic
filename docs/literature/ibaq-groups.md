# Compare iBAQ replicate means and standard deviations

The Java `protein-groups` command reports measurements by condition before and after filtering. It accepts the original [P230 supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339613.1/mmc2.xlsx) or your own [iBAQ table and sample design](protein-groups.md).

**The licensed MaxQuant search remains skipped.** Start with quantified intensities in linear units. Check the treatment of zeros and missing measurements before interpreting a bar or a difference between groups. The command does not perform peptide identification.

```sh
java -jar omicsmatic.jar protein-groups p230 --input mmc2.xlsx --out study
java -jar omicsmatic.jar protein-groups ibaq --input data.tsv --design samples.tsv --out summaries
```

The first command checks the workbook checksum, reads Table S4 from the worksheet named Table S3 and compares four conditions with WT. For your own data, use a design with `sample` and `group` columns. Add `--reference GROUP` if you need the [pooled and Welch tests](ibaq-sensitivity.md). A reference is optional for descriptive summaries.

## Read the output

Each row describes one protein group and one condition. Keep the complete `protein_id` including any semicolon-separated accessions. The tables follow protein input order and then the first occurrence of each condition in the sample design. Match by identifier and condition, since plotted and spreadsheet orders can differ.

| File | Rows | Use |
| --- | --- | --- |
| `group-input.tsv` | Every input protein and condition | Compare recorded and positive-only measurements. The whole protein has `eligible=1` only if at least two thirds of the measurements are positive in **each** condition. |
| `group-summary.tsv` | Eligible proteins and conditions | Compare means and sample SDs on the raw, observed log2 and filled log2 scales. Check imputation counts against `imputed.tsv` and `quantiles.tsv`. |
| `excluded.tsv` | Excluded protein groups | Identify the failed filter and inspect each affected condition in `group-input.tsv`. |

In `group-input.tsv`, the counts `positive`, `zero` and `absent` sum to `replicates`. The recorded statistics include explicit numeric zeros and omit blanks and NA. The positive statistics omit all three. An all-zero triplicate therefore has recorded mean and SD of zero, with no positive mean or SD. Numeric zeros alone cannot establish protein absence.

In `group-summary.tsv`, the counts `observed`, `imputed` and `unresolved` sum to `replicates`. Raw statistics use the original positive intensities. Observed log2 statistics use those same measurements after transformation. Filled statistics also include the existing MinDet replacements at the first percentile for each sample. Arithmetic mean on the raw scale and the antilog of a log mean generally differ. All SDs use the sample denominator n−1. A mean requires at least one observation and SD requires two.

**If unresolved entries remain, check sample assignment and the retained measurements.** When the quantile cannot be estimated, both filled statistics for that condition are NA. With a reference, an unavailable quantile on a nonempty matrix fails the comparison. A missing input gives SKIP3. Restore the table or workbook. For FAIL2, check the supplied columns, design, intensity values and workbook version. Read `WARNINGS.md` and rerun in a new directory.

## Check the published example

[Yoon et al., Figure 3D and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/) show three proteins and five conditions in triplicate. Table S4 has 472 protein groups, 4,191 positive intensities, 2,889 explicit zeros and no absent cells. The filter retains 168 proteins. MinDet replaces 95 entries across 95 condition summaries.

| Protein group | WT | A110T | L266S | G267S | R359C | Retained |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| NCOR1 | 3 | 3 | 3 | 3 | 3 | Yes |
| NCOR2 | 3 | 3 | 3 | 3 | 3 | Yes |
| KDM1A | 3 | 1 | 0 | 0 | 3 | No |

The table counts positive intensities. **KDM1A is shown in the figure but fails the stated completeness rule under the zero-as-missing convention.** Its A110T measurements include two zeros and one value of 51,333. The recorded mean is 17,111 with sample SD about 29,637. The positive-only mean is 51,333 with undefined SD. The single positive observation cannot support a three-replicate comparison. Do not add KDM1A to the filtered statistical results based on the figure alone.

For NCOR1 the recorded R359C mean is about 8,993,833 and the WT mean is about 7,902,033. These are descriptive values from the workbook. The authors’ precise plotting inputs, handling of zeros for individual panels and significance annotations are unverified. The software does not reconstruct the figure's significance stars or infer biological effects.

## Independent checks

Use Python 3.11 or later with openpyxl, base R and a Java executable JAR. The [verification script](../../tools/literature/ibaq_groups/verify.py) checks the original workbook hash, extracts the data independently and runs both Java commands and a [base R calculation](../../tools/literature/ibaq_groups/reference.R). Use exact paths to the two executables.

```sh
python tools/literature/ibaq_groups/verify.py --java /path/to/java --rscript /path/to/Rscript \
  --jar omicsmatic.jar --workbook mmc2.xlsx --out verification
```

Across the 2,360 input rows and 840 retained rows, all identifiers, counts, eligibility decisions and undefined entries agreed. The 12,967 numeric summaries matched within 1e-11 times the larger of one and the absolute R value. The original matrix, contrasts, exclusions, imputations, quantiles, design and extracted measurement table were unchanged from the previous package. See [validation results](ibaq-groups/RESULTS.json) for checksums and observed differences.
