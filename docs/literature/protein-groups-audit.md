# Read and check protein-group measurements

Use `protein-groups audit` to turn a MaxQuant proteinGroups.txt export or the published P014 workbook into aligned peptide-count, sequence-coverage and intensity matrices. Start with `samples.tsv` to see which samples have peptide support without a positive intensity. Check individual measurements before choosing a filter.

**Licensed searches remain skipped.** This Java command reads existing measurements. It cannot assign spectra, run MaxQuant or MaxDIA, identify the acquisition mode or recalculate the authors' false discovery rates. See [design and licensed runtime requirements](maxquant-workflows.md) for the separate search workflow.

For scored exports with forward and reverse groups, [check the score thresholds and reported ratios](protein-group-fdr.md) before selecting measurements.

## Run the published example

Download the original [Supplementary Table 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851940.1/41586_2025_9843_MOESM17_ESM.xlsx). Save the file unchanged. Replace JAR with the path to the executable OmicsMatic JAR. Each command needs a fresh output directory.

```sh
java -jar JAR protein-groups audit --format p014 --input 41586_2025_9843_MOESM17_ESM.xlsx --out fossil --no-config --no-log
```

The workbook must have SHA-256 `7cf929b216a3f8bcaef9639978e8dadd3db30100f150633d92d3586736d34603`. The reader takes the headers from row 2 on the proteinGroups sheet and reads rows 3–35. It excludes the title, empty row and database legend. The [Nature paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/) describes MaxQuant 2.5.1.0 with Andromeda and a subsequent MaxDIA search with libraries from data-dependent acquisition. Table 15 gives no separate DDA or DIA label.

The 33 groups contain 59 distinct identifiers. Eleven groups have multiple identifiers. The MS/MS counts sum to 71. The four specimens have different counts of groups with peptide evidence and groups with a positive intensity.

| Specimen | Positive peptides | Positive coverage | Positive intensity | Peptides with zero intensity | Intensity sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fossil_Sm | 22 | 22 | 19 | 3 | 31,337,110,099.99999 |
| Fossil_Gg | 15 | 15 | 14 | 1 | 35,242,466,500 |
| Fossil_Xi | 20 | 20 | 18 | 2 | 38,429,079,600 |
| Fossil_M-D | 11 | 11 | 10 | 1 | 17,653,052,600 |

Rows 3 and 4 together show collagen support in Sm and M-D, consistent with the two specimens described by the authors. Row 3 has both specimens and row 4 only Sm. Keep the two groups separate and preserve the authors' uncertainty about the species of M-D.

**Seven zero intensities accompany positive peptide counts.** Inspect S6, V6, S16, U16, S24, T24 and U24. **Fourteen totals differ from the sums of the four displayed specimen values.** The largest absolute difference is 4,000,000 at row 19. Cell S11 contains exactly 1801799999.99999 in the worksheet XML. R11 minus the sum of S11 through V11 is 68000.00001. Across all rows the reported totals sum to 122,657,734,900 and the specimen values sum to 122,661,708,799.99999. The export alone cannot distinguish rounding from other causes. Preserve the original totals.

## Run your own export

Supply a literal UTF-8 tab-delimited file, optionally gzip compressed. Keep all sample columns for a meaningful comparison with the reported total. The minimal example below uses tabs. Save it as proteinGroups.txt.

```text
Protein IDs	Peptides B	Peptides A	Sequence coverage A [%]	Sequence coverage B [%]	Intensity	Intensity A	Intensity B	MS/MS count
P1;P2	1	0	0	0.5	100	0	99.99999	2
P3	1	2	12	1	10	10	0	1
```

```sh
java -jar JAR protein-groups audit --format tsv --input proteinGroups.txt --out audit --no-config --no-log
```

The intensity matrix has columns B then A. The first group has a delta of 0.00001. The second has peptide support and zero intensity for B. No imputation, transformation, normalization or filtering occurs.

* Include Protein IDs, Intensity and MS/MS count. Separate member identifiers with semicolons. Preserve one record per source row. Repeated identifiers in different rows stay separate.
* Pair each `Peptides SAMPLE` with `Sequence coverage SAMPLE [%]` and `Intensity SAMPLE`. The sample labels must match exactly across families. The peptide columns determine sample order. The overall `Sequence coverage [%]` and other unrelated columns are ignored.
* Use nonnegative integer counts and nonnegative decimal intensities and coverage. Decimal fields accept scientific notation. Coverage is a percentage from 0 to 100. Blank and NA measurements are missing. Zeros are observed. Numeric tokens allow up to 128 characters and a decimal scale from −1024 to 1024.
* Optional fields include Gene names, Protein names, Reverse, Potential contaminant and Only identified by site. Use a plus sign or a blank for each flag. Absent columns appear as NA. Identifier prefixes CON__ and REV__ are counted independently of the flags. For example, row 10 of Table 15 contains two CON__ identifiers and no contaminant flag column.

## Interpret the outputs

| File | Contents |
| --- | --- |
| groups.tsv | Source row, full group identity, names, member counts, flags, MS/MS count and reported intensity. SUM is the exact decimal sum of sample intensities. DELTA is REPORTED minus SUM. MATCH means exact equality. DIFFERENT retains both numbers. INCOMPLETE means the total or at least one component is missing. |
| measurements.tsv | One row per group per sample. The three presence indicators are 1 for positive, 0 for zero and NA for missing. |
| samples.tsv | Counts of positive groups, missing values and disagreements. Only known pairs contribute to disagreement counts. INTENSITY_SUM uses available measurements and is NA if all are missing. |
| peptides.tsv, coverage.tsv, intensity.tsv | Aligned matrices with source ROW, PROTEIN_IDS and one column per sample. Values retain their full source precision. |

**Check analysis-status.json and WARNINGS.md first.** Exit 0 includes warnings about skipped licensed searches, missing flags or measurements, or counts to inspect. On SKIP3 (exit 3) restore the missing file. On FAIL2 (exit 2) check the format, version, headers, row widths, counts, bounds and flags. Use a new directory on retry. A failed audit publishes no partial matrices.

## Repeat the independent checks

Use Python 3.11 or later and absolute file paths for JAVA and JAR. Run these from the repository root with new report names.

```sh
python -B tools/literature/protein_groups/compare.py --workbook 41586_2025_9843_MOESM17_ESM.xlsx --java JAVA --jar JAR --report p014.json
python -B tools/literature/protein_groups/exports.py --source reference --java JAVA --jar JAR --report exports.json --fetch
```

The [workbook comparison](../../tools/literature/protein_groups/compare.py) checks 2,193 fields in each of two runs. One reads the workbook and the other reads a gzip TSV with the three sample-column families in different orders.

The [export comparison](../../tools/literature/protein_groups/exports.py) uses five independent public PRIDE controls in the [source manifest](../../tools/literature/ibaq/charge.json). With network access, `--fetch` retrieves only the required protein-group exports. For offline use, omit it and restore `reference/ACCESSION/proteinGroups.txt` at the recorded digest. The controls are independent of the fossil study.

| PRIDE export | Groups | Samples | Different totals |
| --- | ---: | ---: | ---: |
| [PXD047765](https://www.ebi.ac.uk/pride/archive/projects/PXD047765) | 1,796 | 6 | 1,541 |
| [PXD058540](https://www.ebi.ac.uk/pride/archive/projects/PXD058540) | 593 | 2 | 218 |
| [PXD053008](https://www.ebi.ac.uk/pride/archive/projects/PXD053008) | 1,036 | 8 | 695 |
| [PXD087375](https://www.ebi.ac.uk/pride/archive/projects/PXD087375) | 479 | 2 | 157 |
| [PXD077204](https://www.ebi.ac.uk/pride/archive/projects/PXD077204) | 1,591 | 18 | 1,307 |

The independent calculations agreed across 664,133 fields. They retained 3,918 differences in reported totals, 3,008 measurements with peptides and zero intensity, and 226 disagreements between positive peptide counts and positive coverage. Check the sample columns, export precision and original measurement definitions before interpreting these differences.
