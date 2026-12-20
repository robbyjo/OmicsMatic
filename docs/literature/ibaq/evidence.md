# Reconstruct iBAQ from measured features

Use `reporter-quant ibaq-evidence` when you have a complete, linked, label-free MaxQuant export. It calculates protein abundance in Java using the recorded group assignments, linear feature intensities and each group's theoretical peptide count. You can hide the reported protein intensities and iBAQ values. The optional comparison reads them only after reconstruction.

**Check the assignment and charge settings before using the results.** Use the recorded settings where available. Charge selection is an empirical reconstruction based on five human exports. Keep the reported quantities for study reanalysis.

[P230, Yoon et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/) reported iBAQ with MaxQuant 2.2.0.0. For that study, use the published Table S4 intensities and the [protein group workflow](../protein-groups.md). The original linked measurements and settings needed to reproduce P230 are unavailable here. **MaxQuant execution remains skipped.** The calculation begins after spectral identification, protein inference and matching between runs.

## Choose an operation

Use a new output directory. The examples use original human measurement exports. See the [MaxQuant table definitions](https://cox-labs.github.io/coxdocs/output_tables.html) for the upstream columns.

### Read the original settings

```text
java -jar omicsmatic.jar reporter-quant ibaq-evidence --proteins proteinGroups.txt --input evidence.txt --peptides peptides.txt --mqpar mqpar.xml --parameters parameters.txt --zero-count missing --compare reported --out verified --no-config --no-log
```

This example uses the unmodified [PXD053008 archive](https://ftp.ebi.ac.uk/pride/data/archive/2024/11/PXD053008/MaxQuant_txt.zip). Use the paired settings files from the same analysis. The command matches the XML version, settings and quantitative restrictions with the parameter export. It checks each `Raw file` stem and `Experiment` against the recorded design. Multiple raw runs can share an experiment. **INCOMPLETE** means some XML runs have no evidence. Confirm they were empty and check the source files before using the output.

This mode supports one Standard label-free parameter group, no reference channels or PTM runs, and the modification and counterpart restrictions below. Custom protein quantification, separate LFQ groups, taxonomic splits, ion-count intensities and labeled data are unsupported. The command records the iBAQ log-fit setting. It does not fit a calibration curve. Use [mqpar inspection](../maxquant-workflows.md) to review the design separately.

* XML `quantMode` 1 selects razor ownership and 2 selects unique peptides. XML `ibaqChargeNormalization` true selects `ge2-or-one` and false selects `all`. The mapping is empirical. A missing flag stops settings-based reconstruction. Verify the rule independently before using manual mode. Explicit choices that conflict with the design stop the calculation.
* `ge2-or-one` sums eligible positive intensities by charge within each group and experiment. It uses the lowest observed charge of at least two. **Use charge one only if it is the sole positive charge.** With charges one and three, choose three. Recompute the choice for the pooled total. The strict `lowest-ge2` option remains available for historical comparisons.
* **ZERO_COUNT** means iBAQ is undefined. The default `--zero-count fail` stops on an unflagged group without any theoretical peptides. Use `--zero-count missing` only after reviewing the reference. It keeps the signal and numerator, writes `NA` for abundance and preserves literal `NaN` in the reported column. A finite reported value here triggers **DISCREPANCY**. A nonfinite reported value with a positive count fails comparison.

### Unique peptides with charge selection

```text
java -jar omicsmatic.jar reporter-quant ibaq-evidence --proteins proteinGroups.txt --input evidence.txt --peptides peptides.txt --assignment unique --charge lowest-ge2 --compare reported --out checked --no-config --no-log
```

This configuration matches [PXD047765](https://www.ebi.ac.uk/pride/archive/projects/PXD047765). Its [settings file](https://ftp.ebi.ac.uk/pride/data/archive/2024/03/PXD047765/mqpar.xml) enables iBAQ charge normalization. The XML flag establishes that setting. The calculation below was inferred from the public measurements.

1. Use `Unique (Groups)` equal to `yes`. Counting linked groups alone would misclassify 127 peptides marked `no` with one group link.
2. Sum all eligible positive measurements by charge for each group and experiment. Select the lowest observed charge of at least two and divide its sum by `iBAQ peptides`. Retain the sum over all eligible charges separately.
3. Pool the measurements for `TOTAL` and repeat the selection. Simply adding the experiment numerators disagrees with 302 of the 1,699 published totals.

For group 0 the all-charge intensity was reported as 43,454,000. The three selected charge-2 observations sum to 801,960. Dividing this by 15 gives 53,464, the released iBAQ. Dividing the reported all-charge intensity by 15 instead gives about 2,896,933.

### Recorded razor assignments with all charges

```text
java -jar omicsmatic.jar reporter-quant ibaq-evidence --proteins proteinGroups.txt --input evidence.txt --assignment razor --charge all --compare reported --out checked --no-config --no-log
```

This configuration matches [PXD058540](https://www.ebi.ac.uk/pride/archive/projects/PXD058540). Use the position of each peptide in `Peptide IDs` and its corresponding `True` in `Peptide is razor`. Assign a measurement once to its owner and sum across charges. Selecting only the lowest charge of at least two here changes 716 values, including two cases with only charge 1. The study's released [parameters](https://ftp.ebi.ac.uk/pride/data/archive/2025/03/PXD058540/parameters.txt) specify razor assignment. Agreement with the all-charge reconstruction does not establish the internal implementation.

## Input and filtering rules

Use complete, matching literal tab-separated UTF-8 files, optionally gzipped with a `.gz` suffix. Leave technical rows in place for link checks. Use integer IDs from the original export. Preserve semicolon order and case.

| File | Required fields |
| --- | --- |
| `proteinGroups.txt` | `id`, `Protein IDs`, `iBAQ peptides`, `Evidence IDs`, `Peptide IDs`, `Peptide is razor`, `Reverse`, `Potential contaminant`, `Only identified by site` |
| `evidence.txt` | `id`, `Protein group IDs`, `Peptide ID`, `Experiment`, `Charge`, `Intensity`, `Modifications` |
| `peptides.txt` required for unique mode, optional link check for razor | `id`, `Protein group IDs`, `Evidence IDs`, `Unique (Groups)` |

* Supply both assignment and charge choices in manual mode. For settings mode, also retain the exact `Raw file` column in the evidence table. Each peptide requires exactly one recorded razor owner. Where available, peptide, group and evidence links are checked in both directions. Group IDs and protein keys must be unique. Groups with a `+` flag are excluded after checking links. Signals do not transfer from an excluded owner.
* Both exports used the same restrictions on modifications. Permit unmodified observations, methionine oxidation and protein N-terminal acetylation under their literal export names. If any row carries another modification, exclude the entire peptide ID across all experiments, even when that row has blank intensity. In PXD047765 this affects 139 IDs. Looking only at positive measurements misses 19 IDs and changes 22 values. Use this command only when this restriction matches the intended analysis.
* Use positive theoretical counts for numeric estimates. Check these independently with [ibaq-counts](README.md) and the matching protein reference. For previously selected measurements use [ibaq](../reporter-quant.md) directly.
* Omit `--compare reported` to reconstruct without reading reported quantities. For comparison, supply the `Intensity` and `iBAQ` columns for the total and each experiment, such as `Intensity MOCK0` and `iBAQ MOCK0`. The experiments are those present in the evidence file. `TOTAL` is reserved.

## Read the results

**Inspect `WARNINGS.md` and `analysis-status.json` first.** A completed calculation may contain differences from the source.

* `groups.tsv` records group eligibility. `measurements.tsv` gives each feature's assignment and exclusion decision. Follow `INCLUDED_IN_CHARGE_SUM` to `charges.tsv` to see whether that charge entered the numerator for the sample or total.
* `ibaq.tsv` shows each selected charge, all-charge sum, numerator, denominator, abundance and status. `NO_SIGNAL` means no positive eligible measurement. `NO_ELIGIBLE_CHARGE` means positive measurements exist but the charge rule excluded all of them. The detailed export uses zero for both unavailable values, matching the printed-table convention. This last state applies to strict `lowest-ge2` when only charge one survives. Keep `ZERO_COUNT` separate from both states.
* `protein-groups.tsv` contains experiments only. All unavailable states use `NA`. Check the design before downstream testing. Keep all identifiers and measurement-level files private.
* `comparison.tsv` checks the all-charge sum and reconstructed iBAQ separately. It also tests the shortcut of dividing published intensity by the supplied count. A pair agrees when its absolute difference is at most 0.0001 times the larger value. **DISCREPANCY** means check version, assignments, settings, counts and precision. Preserve the original measurements.
* **SKIP3** means a required input is unavailable. Restore the complete permitted export or skip the analysis. **FAIL2** means invalid arguments, malformed data, inconsistent links or an execution failure. Correct the indicated issue and use a new output directory.

## Independent comparison

The [charge verifier](../../../tools/literature/ibaq/charge.py) walks each group's linked evidence and compares the charge bins, choice, sums, numerator, theoretical count, iBAQ, status and downstream matrix. The published intensity and iBAQ columns in the protein and peptide tables are then blanked, preserving the count. A separate explicit-mode run must reproduce all five reconstruction tables byte for byte. The earlier [two-export check](../../../tools/literature/ibaq/evidence.py) remains available.

| Human deposit | Export version | Assignment | Numeric iBAQ matches | Mismatches using all charges | Mismatches using strict lowest-ge2 | Only charge one |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| [PXD047765](https://www.ebi.ac.uk/pride/archive/projects/PXD047765) | 2.1.4.0 | Unique | 11,893 / 11,893 | 5,950 | 0 | 0 |
| [PXD058540](https://www.ebi.ac.uk/pride/archive/projects/PXD058540) | 1.6.14.0 | Razor | 1,662 / 1,662 | 0 | 716 | 2 |
| [PXD053008](https://www.ebi.ac.uk/pride/archive/projects/PXD053008) | 2.4.7.0 | Razor | 8,550 / 8,550 | 2,098 | 3 | 3 |
| [PXD087375](https://www.ebi.ac.uk/pride/archive/projects/PXD087375) | 2.4.14.0 | Razor | 954 / 954 | 374 | 13 | 13 |
| [PXD077204](https://www.ebi.ac.uk/pride/archive/projects/PXD077204) | 2.2.0.0 | Razor | 28,576 / 28,576 | 4,750 | 20 | 20 |

Each comparison includes component experiments and pooled totals. These observations overlap. The four XML files with charge normalization enabled supported the charge-one fallback in all 36 affected values. PXD058540 uses explicit all-charge reconstruction. Its original charge flag is unknown here. The fallback would miss 714 values in this export.

* PXD053008 exposed the three charge-one-only discrepancies in the earlier rule. Group 1022 separately has a theoretical count of zero and nine original `NaN` values. All nine retain their all-charge signal checks and are excluded from the numeric iBAQ count.
* PXD087375 distinguishes choosing charge three over one when two is absent in two comparisons. Its [metadata](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD087375) describes version 2.2.0.0. The [XML](https://ftp.ebi.ac.uk/pride/data/archive/2026/11/PXD087375/mqpar.xml) and [parameters](https://ftp.ebi.ac.uk/pride/data/archive/2026/11/PXD087375/parameters.txt) both record 2.4.14.0, used here.
* PXD077204 independently tests the same version as P230. Its 36 runs represent 18 experiments. The study populations and measurements differ. Keep P230-specific reproduction pending.

### Repeat the checks

Use Python 3.11+ and Java 21 from the repository root. The [control manifest](../../../tools/literature/ibaq/charge.json) records original URLs, sizes, SHA-256 digests and ZIP ranges. The optional `--fetch` downloads missing controls only. Omit it to work offline with the matching files in `reference/ACCESSION/`. Use a new report path. If network access is unavailable, restore the indicated public export locally or skip this comparison. No licensed runtime is required.

```text
python -B tools/literature/ibaq/charge.py --source reference --java JAVA --jar JAR --report comparison.json --fetch
```
