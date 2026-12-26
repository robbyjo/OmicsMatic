# Protein-group measurement tables

`protein-groups` processes previously quantified protein groups in Java.
[Read P230 directly from mmc2.xlsx](ibaq-sensitivity.md) using `protein-groups p230`. For independent tables use `protein-groups ibaq --reference GROUP` to compare pooled and Welch tests before and after MinDet.

The `ibaq` mode follows the measurement preparation in [P230, HDAC3](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/).
The `tmt` mode follows the reported inclusion rules in [P144, mitochondrial
ribosomal RNA](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/).
Both modes require quantified intensities. They skip spectrum identification,
reporter correction, protein inference and licensed MaxQuant, Andromeda or Perseus
execution. The optional iBAQ reference comparison includes significance tests.

```sh
java -jar omicsmatic.jar protein-groups ibaq --input ibaq.tsv --design samples.tsv --out ibaq-run
java -jar omicsmatic.jar protein-groups tmt --input proteinGroups.txt --design reporters.tsv --out tmt-run
```

For [iBAQ means and sample SDs](ibaq-groups.md), compare all conditions in
`group-input.tsv` with eligible conditions in `group-summary.tsv`. Inspect explicit zeros
separately from blanks. P230 reports the KDM1A eligibility warning.

## Required inputs

Use a tab-separated table with a header. Each row represents a distinct
protein group. The ID column defaults to `Protein IDs`. Use `--id-column` to
select another unique identifier. Preserve semicolon-separated protein IDs
as one group. Supply nonnegative, finite, **unlogged** intensities. Both modes
interpret zero, blank and `NA` as missing. Confirm this convention against
the exporting software. A positive intensity of one is an observed value,
even though its log2 value is zero.

The design TSV selects the columns, maps replicates to conditions and
specifies output column order. Each `sample` must name an exact intensity
column and occur once. The `group` field specifies the condition. For example,
a six-sample iBAQ table could use the following design.

```tsv
sample	group
WT_1	WT
WT_2	WT
WT_3	WT
A110T_1	A110T
A110T_2	A110T
A110T_3	A110T
```

Include all experimental groups that should participate in filtering.
Unlisted intensity columns are ignored. For TMT, use the exact corrected
reporter column names in `sample`, such as `Reporter intensity corrected 0`.

## Output and interpretation

Each new output directory contains `matrix.tsv`, `excluded.tsv`,
`manifest.yaml` and `analysis-status.json`. The matrix starts with
`protein_id` and preserves the original order of retained groups.
The exclusion table gives the first failed criterion per omitted group.
The manifest includes input hashes and counts.

- **iBAQ** applies log2 to observed values, then requires at least two-thirds
  observed in **every** condition. A condition with four samples needs three
  observations. By default each missing cell in a retained row receives its sample's
  1st percentile of the retained, observed log2 values. Interpolation uses
  R quantile type 7. The paper names MinDet. The quantile of 0.01 follows
  the [imputeLCMD function default](https://github.com/cran/imputeLCMD/blob/23debc0c095e85072f9d352ec7c531e17a5c70b2/R/impMinDet.R).
  Inspect `quantiles.tsv` for observed counts and replacement values, and
  `imputed.tsv` for individual replacements.
  Use [MinDet sensitivity checks](ibaq-sensitivity/mindet.md) to change the primary
  quantile with `--mindet-q` or compare several with `--mindet-grid`.
- **TMT** requires the columns `Reverse`, `Potential contaminant`,
  `Only identified by site` and `Unique peptides`. A plus sign in any flag
  excludes the row. Unflagged fields should be blank. The peptide count
  must be an integer of at least one for inclusion. Keep rows with every
  replicate observed in **at least one** condition. Corrected reporter
  intensities retain their input scale and missing values remain `NA`.

**Review any `WARNINGS.md` before using the matrix.** No retained rows
produce a header-only matrix. A sample with no observations after filtering
has no estimable quantile and retains `NA`. Both conditions produce
warnings. Check group membership and the measurement scale before proceeding.

**SKIP3** indicates an unavailable input. Restore it and use a new output
directory. **FAIL2** indicates a failure such as a repeated sample, duplicate
protein ID, incorrect column name, unsupported flag or negative measurement.
Correct the reported problem and rerun. Neither status publishes partial
measurement tables.

## Reproduce the numerical comparison

The [verifier](protein-groups/verify.py) requires Python with openpyxl, Rscript
and two files under `--source`. Download the [P230 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339613.1/mmc2.xlsx)
as `p230.xlsx` and the [pinned R function](https://raw.githubusercontent.com/cran/imputeLCMD/23debc0c095e85072f9d352ec7c531e17a5c70b2/R/impMinDet.R)
as `impMinDet.R`. Preserve the downloaded bytes. Both hashes are checked
before running R.

```sh
python docs/literature/protein-groups/verify.py --java /path/to/java --jar omicsmatic.jar \
  --rscript /path/to/Rscript --source /path/to/sources --work new-check --receipt new-receipt.json
```

The workbook's sheet name is `Table S3`, its caption says Table S4 and its
header is in row 2. The verifier reads the 472 protein groups and 15 intensity
columns, covering five conditions in triplicate. The R reference independently
filters rows before calling `impute.MinDet`. The expected result has 168
retained groups, 304 excluded groups and 95 imputed cells. The comparison
checks all 2,520 retained measurements, all quantiles, replacement locations
and values, and ordered group IDs. Numeric absolute tolerance is 1e-11.

The P144 fixture uses seven synthetic rows for exclusion flags, peptide
counts and group completeness. It also checks missing designs and duplicate
samples. For the full public corrected reporter table from PRIDE, see
[the P144 study comparison](tmt-effects.md). That independent check uses
all 9,280 groups and separates completeness in one condition from
completeness across the entire ten-channel panel.
