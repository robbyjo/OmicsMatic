# Metilene matrix preparation and call filtering

`metilene prepare` builds a methylation matrix from sorted sample bedGraphs. `metilene filter` selects and summarizes rows from the ten-column output of differential region discovery, predefined-region tests or individual CpG tests. The comparison target for both preparatory scripts is metilene 0.2-8. P174 names metilene and states its selection criteria. Its environment file omits a metilene version. [Upstream distribution and user guide](https://www.bioinf.uni-leipzig.de/Software/metilene/)

## Prepare a two-group matrix

```text
sample	group	bedgraph
tumor_C1	tumor	data/tumor_C1.bedGraph.gz
normal_N1	normal	data/normal_N1.bedGraph.gz
```

```sh
java -jar omicsmatic.jar metilene prepare --samples design.tsv \
  --group-a tumor --group-b normal --scale fraction --out prepared
```

Supply one biological sample per row. Choose group names that are distinct case-sensitive prefixes for the downstream program. Relative paths resolve against the manifest directory. Tracks use one assembly and tab-separated zero-based, half-open intervals. Sort each track by chromosome in lexical order, then by start. Resolve overlaps within a sample before running. Between samples, overlapping intervals are split at every distinct start and end, as in `bedtools unionbedg`. For a single-CpG interval, the resulting end is the one-based position of that CpG. A wide bedGraph interval can produce several segment ends. Use one-base inputs when subsequent tests require measured positions for individual CpGs.

The output `matrix.tsv` has `chrom`, `pos` and a column for each sample. Group A precedes group B and the input order is preserved within each group. The header repeats group names as in the Perl script. `samples.tsv` records each output column’s original sample ID, group and source checksum. Uncovered sample cells contain `NA`. Repeated endpoints from adjacent segments are handled at the boundary. No unmeasured values are imputed.

| Input scale | Expected fields | Matrix value |
| --- | --- | --- |
| `fraction` | Chromosome, start, end, value in [0,1] | Original numeric spelling is preserved. |
| `percent` | Same four fields, value in [0,100] | Value divided by 100. |
| `counts` | Six MethylDackel fields, including integer methylated and unmethylated counts in columns 5–6 | Methylated / total. Zero depth becomes `NA` with a warning. |

Four-column input accepts explicit `NA` and `.` for missing values. Explicit zero remains zero. The Perl pipeline uses `sed 's/end/pos/'` on every output line and can rewrite a contig whose name contains lowercase `end`. Java rejects this ambiguity and reports the file and row. Assign such contigs consistent aliases across all the analysis inputs. A missing prerequisite exits 3. Invalid coordinates, overlapping or unsorted tracks and incompatible scales exit 2. Retry in a fresh output directory after addressing the recorded warning.

## Filter original calls

```sh
java -jar omicsmatic.jar metilene filter --calls discovery.tsv --profile original --out filtered
java -jar omicsmatic.jar metilene filter --calls discovery.tsv --profile p174 --out signature
```

Use the original headerless ten fields in their existing order. The columns are chromosome, start, end, adjusted P value, mean methylation difference, CpG count, Mann–Whitney P value, two-dimensional KS P value, group A mean, group B mean. The difference is group A minus group B. The difference and group means are fractions. Divide percentage-point differences and percentage group means in P174 Table S8 by 100 before filtering. The tests’ P values in columns 7 and 8 are unused by the Perl selection. The original single-CpG output can contain a dot in its KS column.

| Profile | Adjusted P | Absolute difference | CpG count | Length, end − start |
| --- | --- | --- | --- | --- |
| `original` | <0.05 | ≥0.10 | ≥10 | ≥0 |
| `p174-discovery` | <0.05 | ≥0.10 | ≥10 | >0 |
| `p174` | <0.01 | >0.10 | ≥10 | >0 |

The first row reproduces the upstream Perl filter defaults. The other rows use the paper’s two reported stages. Each CLI threshold override keeps the profile’s inclusive or strict comparison. Original coordinates and number spelling are preserved in `filtered.tsv` (eight headerless columns, omitting the two raw test P values) and `differences.bedGraph` (chromosome, start, end, signed difference). `summary.tsv` gives tested and retained counts and the sign of the difference among retained rows. The original companion R script also makes six diagnostic PDF panels. This CLI produces the numeric tables. An empty passing set gives empty call files, zero counts and a visible warning. Invalid q, fraction or mean fields stop the analysis before result publication.

[P174 paper evidence](PAPERS.md) · [Native comparison](NATIVE-COMPARISON.json)

## Human data comparison

Six libraries from three paired colorectal tumors and adjacent normal tissues in the Hansen WGBS dataset supplied 8,000 sparse chromosome 22 sites and 1,500 sites with complete coverage. The Java and original Perl/BEDTools matrices were byte-identical, including all 3,043 absent cells. On a second 2,000-site panel, the count and percentage conversions matched all 1,435 missing values per profile. The maximum differences from the R fractions on 10,565 measured cells were 5.0 × 10⁻¹⁶ for counts and 1.0 × 10⁻¹⁵ for percentages. [Published count data](https://github.com/bioc/bsseqData/tree/303d335ce00cc0662dbe4ccdea57840723123e48) · [Scale comparison](NATIVE-SCALES.json)

Default Perl filtering and the Java implementation retained 22 of 314 de novo regions, 25 of 613 predefined regions, and zero of 11,150 single-CpG calls. The default ten-CpG minimum excludes individual CpGs. Applying both default and permissive thresholds yielded twelve byte-identical result tables and bedGraphs. The predefined-region comparison used corrected integer BED coordinates. The archived pilot had scientific-notation coordinates that the original executable could misread. Use integer start and end fields. [Direct comparison](NATIVE-COMPARISON.json) · [Source fingerprints](NATIVE-SOURCES.json) · [Scientific retention](NATIVE-RETENTION.json)

All measured matrices, filter tables and diagnostic controls were rerun after the original adapter’s sparse-BED correction. The 28 repeated native tabular products matched byte for byte. [Final artifact verification](NATIVE-FINAL.json)
