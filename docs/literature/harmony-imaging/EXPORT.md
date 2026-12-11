# Review Harmony plate, object and published measurement tables

Use `harmony-imaging export` to inspect an existing measurement export. Native pixel measurements from TIFF images are available through a separate command. [Image measurement guide](NATIVE.md)

```sh
java -jar omicsmatic.jar harmony-imaging export \
  --input PlateResults.txt --column-list true --out plate-columns

java -jar omicsmatic.jar harmony-imaging export \
  --input cells.txt --metric 'Cells - Morphology_Nucleus Area [µm²]' --out cell-area

java -jar omicsmatic.jar harmony-imaging export \
  --input MOESM7.txt --layout table --group-by Treatment,Timepoint \
  --metric Intensity --out treatment-timepoint
```

The Harmony layout locates the header containing `Row` and `Column` after the instrument metadata. It retains well, plane, timepoint, field and object identifiers when present. `--layout table` reads a published author table from its first nonblank header. The default delimiter is a tab. Use `--delimiter comma` for a CSV. Plain and gzip-compressed files are supported. UTF-8 and marked UTF-16 encodings are recognized automatically. For another supported encoding, set `--encoding` explicitly.

**Select measurements by their exact source names.** The column listing preserves names, units, order and duplicates. A requested measurement must match exactly one column. `--metrics names.txt` accepts multiple names, one per line. A vendor column already labeled “Mean per Well” represents a well-level observation. A pooled mean across cells requires the corresponding object data or suitable counts.

## Outputs

| File | Contents |
| --- | --- |
| `columns.tsv` | Source columns and their positions |
| `preamble.tsv` | Nonempty metadata cells before the measurement header |
| `observations.tsv` | Included original values and identifiers, in input order, with their source record numbers |
| `excluded.tsv` | Row identifiers and the first applicable exclusion for each filtered observation |
| `summary.tsv` | Per group and metric, total rows, observed and missing counts, sum, mean, median, minimum and maximum |

A Harmony export defaults to a group per well, timepoint and plane when those columns exist. A plain author table defaults to a single group. Supply `--group-by` to specify different source columns. A blank, `NA`, `N/A`, `NaN` or `.` measurement remains missing. A group with zero finite measurements has NA distribution statistics. The median for an even count is the mean of the middle pair. For large groups, `--median false` allows streaming without retaining the values used for sorting. With `--positive-at-least 1`, the output also reports how many observed values meet the threshold and their fraction among nonmissing values. Applied to punctum counts, this gives the fraction of measured objects with at least one punctum.

## Reproduce a published cell selection

The public U2OS reference includes an instrument export, the source authors' excluded-well workbook, optical plane selection and their filtered per-well summaries. The qualifying example uses the first three complete wells, the first of which the authors excluded. The 861-feature completeness list was determined using the original plate. Recomputing that list on a subset could change the decision for individual cells. [Original dataset](https://doi.org/10.5281/zenodo.18184315) · [Reference and author comparison](REFERENCE-COMPARISON.json)

```sh
java -jar omicsmatic.jar harmony-imaging export \
  --input 'objects_population - cells.first-three-wells.txt' \
  --metric 'Cells - Morphology_Nucleus Area [µm²]' \
  --exclude-wells excluded-wells.tsv --exclusion-plate MW00923052901 \
  --plane 1 --complete-columns complete-columns.txt \
  --range-column 'Cells - Morphology_Nucleus Area [µm²]' \
  --min 120 --max 1000 --range-rule closed --out area-120-1000
```

The exclusion table must name `Row` and `Column`. When it has a `plate` column, provide that table’s exact plate ID. Match this ID to the input plate using its metadata. The program applies well exclusions, plane selection, missing required measurements and finally the numerical range. Closed intervals retain their endpoints. Use `--range-rule open` for strict inequalities. An explicit `--complete-prefix` provides an alternative for analyses requiring every column sharing a prefix.

**For SKIP3**, restore the named input from the reference manifest or supply your own file. **For FAIL2**, inspect `WARNINGS.md`, check the delimiter, encoding, column uniqueness and selected identifiers, then use a new output directory. The original-data verifier checks the identity of included cells as well as counts and medians. [Export verifier](../../../tools/literature/harmony-imaging/verify_export.py) · [Published well comparison](../../../tools/literature/harmony-imaging/verify_reference_wells.py)

The packaged command matched all 22,924 selected values in 5,731 original cell records and both reported fields across 308 wells containing 671,679 nuclei. After applying the authors' exclusions, the two eligible U2OS wells had 1,733 and 1,842 cells in the 120–1,000 µm² range. Their median nuclear areas were 268.684 and 261.967 µm², exactly as published. The exported headers, complete-case feature list, ranges, counts and verification hashes are recorded in [EXPORT-VALIDATION.json](EXPORT-VALIDATION.json).
