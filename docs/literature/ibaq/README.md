# Calculate observable peptide counts for iBAQ

**Check the iBAQ charge setting and zero counts.** The [Java measurement workflow](evidence.md) reads paired settings, checks raw-file assignments and preserves undefined values. Five human exports supplied 51,635 numeric comparisons. P230 still lacks original linked features.

**Keep the original iBAQ values when reanalyzing a published table.** Dividing reported total intensity by a correct theoretical count can give a different result. The [PXD047765 comparison](#human-export-checks) below found 5,950 differences across 11,893 values. Check how the study selected and summed measurements before interpreting a reconstructed abundance.

The [P230 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/) used MaxQuant 2.2.0.0 and released processed iBAQ intensities. The exact denominator settings and contributing signals were unavailable for a direct check. Keep the licensed search skipped. This Java calculation starts with supplied human protein groups and uses no MaxQuant software, bundled database or automatic downloads.

## Choose the input

Supply a tab-separated `groups.tsv` with a unique `Protein IDs` column. Each row identifies one group. For a single accession, leave out `--group-policy`. For semicolon-separated groups, check the order first. Set `--group-policy leading` only if the first ID determines the denominator. The command preserves the entire group key and looks up only that first accession. It never tries another member on failure.

Supply the same protein FASTA release used for the measurements. Use a plain first token or UniProt `sp|accession|entry` or `tr|accession|entry` headers. Case and isoform suffixes matter. Selected entries must contain uppercase standard amino acids or U (selenocysteine). The reader streams the file and retains counts for the requested accessions. Inputs can be gzip compressed with a `.gz` suffix.

Choose both flags explicitly.

* `--enzyme trypsin` excludes a boundary after K or R when the next residue is P. `--enzyme trypsin-p` includes it. See the [enzyme definitions](https://cox-labs.github.io/coxdocs/andromeda_enzymes.html).
* `--min-length 6` implements the [6–30 convention](https://pmc.ncbi.nlm.nih.gov/articles/PMC4510071/). Both exports checked below used a minimum search length of seven and their counts agreed with `--min-length 7` and `--enzyme trypsin-p`. Both ends of the interval are inclusive. Count each occurrence, including a qualifying terminal segment. Keep initial methionine, allow no missed cleavages and do not deduplicate repeats.

## Run

For a reusable denominator table, run the first command. Add the measurement table in the second step. The third command combines both steps in a fresh directory.

```text
java -jar omicsmatic.jar reporter-quant ibaq-counts --proteins groups.tsv --fasta human.fasta --enzyme trypsin-p --min-length 7 --group-policy leading --out review --no-config --no-log
java -jar omicsmatic.jar reporter-quant ibaq --input intensities.tsv --proteins review/counts.tsv --out abundance --no-config --no-log
java -jar omicsmatic.jar reporter-quant ibaq --input intensities.tsv --proteins groups.tsv --fasta human.fasta --enzyme trypsin-p --min-length 7 --group-policy leading --out combined --no-config --no-log
```

`counts.tsv` contains the original group key and positive integer `observable_peptides`. If that exact column is also supplied with a FASTA, every value must agree. Use this for an explicit cross-check. To use externally verified counts directly, omit FASTA and counting options. `denominator-audit.tsv` lists the leading accession, sequence length, member count, settings, computed and supplied counts. The manifest records input hashes. See [measurement format and downstream steps](../reporter-quant.md) for the summed linear signals, missing values and handoff to `protein-groups`.

**SKIP3** means an input file is unavailable. Restore it and rerun in a new directory. **FAIL2** means no analysis tables should be used. Check the error, FASTA release, ID spelling and group order, then verify the settings. Duplicate matches, ambiguous selected sequences, zero counts and disagreements with supplied counts stop the calculation. Never replace a zero with one. Read `WARNINGS.md` and `analysis-status.json` before continuing.

## Human export checks

The [comparison script](../../../tools/literature/ibaq/study.py) checks downloaded files against the [source manifest](../../../tools/literature/ibaq/sources.json). It excludes groups marked reverse, potential contaminant or identified only by site. It passes group IDs, FASTA and reported linear intensity to Java, withholding published counts and iBAQ values. It checks group order, leading sequence lengths, the direct `iBAQ peptides` column and every unrounded Java division.

| Public human export | Version | Rows excluded | Single-ID matches | Multi-ID matches | Positive values within tolerance | Both zero | Outside tolerance |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [PXD058540](https://www.ebi.ac.uk/pride/archive/projects/PXD058540) | 1.6.14.0 | 39 | 499/499 | 55/55 | 1,410 | 252 | 0 |
| [PXD047765](https://www.ebi.ac.uk/pride/archive/projects/PXD047765) | 2.1.4.0 | 97 | 1,529/1,529 | 170/170 | 3,499 | 2,444 | 5,950 |

Each group contributes the total and two or six sample columns, respectively. For printed abundance values, the absolute difference must be at most 0.0001 times the larger value to count as agreement. Both-zero pairs are separate. For example, the PXD047765 group `P0DPI2;A0A0B4J2D5` has intensity 43,454,000 and 15 theoretical peptides. The ratio is approximately 2,896,933.33 and its released iBAQ is 53,464. [Reconstructing from the linked evidence](evidence.md) gives 801,960 from three charge-2 measurements. Dividing this by 15 reproduces 53,464. This empirical selection matched every released value in this export within tolerance. Retain the shortcut discrepancies above. The verifier retains discrepancy counts and examples, and fails if the observed totals change. Neither control establishes how P230 computed its reported intensities.

Place each study’s three files in `reference/PXD058540/` and `reference/PXD047765/` using the URLs and exact filenames in the manifest. Use Python 3.11 or later, a Java executable and a new report path.

```text
python -I -B -X utf8 tools/literature/ibaq/study.py --source reference --java /path/to/java --jar omicsmatic.jar --out check.json
```
