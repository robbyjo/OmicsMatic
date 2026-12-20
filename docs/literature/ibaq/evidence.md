# Reconstruct iBAQ from measured features

Use `reporter-quant ibaq-evidence` when you have a complete, linked, label-free MaxQuant export. It calculates protein abundance in Java using the recorded group assignments, linear feature intensities and each group's theoretical peptide count. You can hide the reported protein intensities and iBAQ values. The optional comparison reads them only after reconstruction.

**Check the assignment and charge settings before using the results.** The two public exports below require different choices. Treat the charge rule as an empirical reconstruction. It matched the printed values in those exports. It has no established equivalence to other versions, settings or instruments.

[P230, Yoon et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/) reported iBAQ with MaxQuant 2.2.0.0. For that study, use the published Table S4 intensities and the [protein group workflow](../protein-groups.md). The original linked measurements and settings needed to reproduce P230 are unavailable here. **MaxQuant execution remains skipped.** The calculation begins after spectral identification, protein inference and matching between runs.

## Choose an operation

Use a new output directory. The examples use two different public human exports. See the [MaxQuant table definitions](https://cox-labs.github.io/coxdocs/output_tables.html) for the upstream columns.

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
| `peptides.txt` in unique mode | `id`, `Protein group IDs`, `Evidence IDs`, `Unique (Groups)` |

* Supply both assignment and charge choices. Each peptide requires exactly one recorded razor owner. Where available, peptide, group and evidence links are checked in both directions. Group IDs and protein keys must be unique. Groups with a `+` flag are excluded after checking links. Signals do not transfer from an excluded owner.
* Both exports used the same restrictions on modifications. Permit unmodified observations, methionine oxidation and protein N-terminal acetylation under their literal export names. If any row carries another modification, exclude the entire peptide ID across all experiments, even when that row has blank intensity. In PXD047765 this affects 139 IDs. Looking only at positive measurements misses 19 IDs and changes 22 values. Use this command only when this restriction matches the intended analysis.
* Use positive theoretical counts for retained groups. Check these independently with [ibaq-counts](README.md) and the matching protein reference. For previously selected measurements use [ibaq](../reporter-quant.md) directly.
* Omit `--compare reported` to reconstruct without reading reported quantities. For comparison, supply the `Intensity` and `iBAQ` columns for the total and each experiment, such as `Intensity MOCK0` and `iBAQ MOCK0`. The experiments are those present in the evidence file. `TOTAL` is reserved.

## Read the results

**Inspect `WARNINGS.md` and `analysis-status.json` first.** A completed calculation may contain differences from the source.

* `groups.tsv` records group eligibility. `measurements.tsv` gives each feature's assignment and exclusion decision. Follow `INCLUDED_IN_CHARGE_SUM` to `charges.tsv` to see whether that charge entered the numerator for the sample or total.
* `ibaq.tsv` shows each selected charge, all-charge sum, numerator, denominator, abundance and status. `NO_SIGNAL` means no positive eligible measurement. `NO_ELIGIBLE_CHARGE` means positive measurements exist but the charge rule excluded all of them. The detailed export uses zero for both unavailable values, matching the printed-table convention. The latter case was absent in the charge-normalized study. Its handling is a conservative choice here.
* `protein-groups.tsv` contains experiments only. Both unavailable states use `NA`. Check the design before downstream testing. Keep all identifiers and measurement-level files private.
* `comparison.tsv` checks the all-charge sum and reconstructed iBAQ separately. It also tests the shortcut of dividing published intensity by the supplied count. A pair agrees when its absolute difference is at most 0.0001 times the larger value. **DISCREPANCY** means check version, assignments, settings, counts and precision. Preserve the original measurements.
* **SKIP3** means a required input is unavailable. Restore the complete permitted export or skip the analysis. **FAIL2** means invalid arguments, malformed data, inconsistent links or an execution failure. Correct the indicated issue and use a new output directory.

## Independent comparison

The [verifier](../../../tools/literature/ibaq/evidence.py) checks every retained group against its local measurement table and the released estimates. It also blanks the published group and peptide intensity fields and iBAQ values while retaining the theoretical counts. All five reconstructed tables were byte-identical with those answers hidden. The rules were developed on these same two exports. This checks independence from the answer columns. Performance in a new cohort remains untested.

| Study | Version | Evidence rows | Eligible groups | Experiments | Values including totals | Both zero | All-charge intensity matches | iBAQ matches |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PXD047765 | 2.1.4.0 | 52,842 | 1,699 | 6 | 11,893 | 2,444 | 11,893 | 11,893 |
| PXD058540 | 1.6.14.0 | 5,880 | 554 | 2 | 1,662 | 252 | 1,662 | 1,662 |

The comparison includes each group's total and component experiments. These values overlap. The earlier reported-intensity shortcut misses 5,950 values in PXD047765. Retain that result as a check on the method.

Place files named in the [measurement manifest](../../../tools/literature/ibaq/measurements.json) in `reference/PXD047765` and `reference/PXD058540`. The manifest records public locations, byte lengths and SHA-256 digests. Run from the repository root with Python 3.11 or later, the Java executable and a new report path.

```text
python tools/literature/ibaq/evidence.py --source reference --java JAVA --jar JAR --report comparison.json
```
