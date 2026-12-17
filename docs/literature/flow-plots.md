# Plot category flows, chords and paired intervals

`flow-plots` draws an offline SVG and exports the coordinates behind each figure. It runs in Java with prepared numeric and categorical tables. The command does not require R, Perl, a reference download or a network connection.

**Read WARNINGS.md before using a plot.** A zero exit code can include warnings about rendering or ignored style information. **SKIP3** means an input is missing. Restore it and retry. **FAIL2** means the command could not use the options or input. Check the indicated columns, finite values, identifiers and bounds. Use a fresh output directory for each run. Failed analyses do not publish a figure or coordinate tables.

## Trace categories across stages

Use a tab-separated file with a header. Each row represents one path. Supply a unique `id`, a positive `weight` and a column of nonempty category labels for each stage. The example below has three paths.

```tsv
id	weight	Before	After
p1	8	A	A
p2	5	A	B
p3	9	B	B
```

```sh
java -jar omicsmatic.jar flow-plots alluvial --input paths.tsv --stages Before,After --out flows
```

The stage list runs left to right. The default sorts labels in Java string order, which can differ from locale-specific R ordering. Use `--order input` for first appearance at each stage. The layout uses wide-form positive weights, ggalluvial's default zigzag ordering and row identity to break ties. Each row keeps its own ribbon, even for repeated paths. Thickness maps to the R `y` aesthetic. Read `strata.tsv` for category totals and `lodes.tsv` for each path's position in each stage. Both tables include the lower bound, midpoint, upper bound and proportion. Colors follow the first stage and repeat after ten levels. Use the tables to disambiguate repeated colors.

## Allocate weighted chords

```tsv
id	source	target	weight
e1	A	B	3
e2	B	C	7
e3	A	B	4
```

```sh
java -jar omicsmatic.jar flow-plots chord --input edges.tsv --out chords
```

Supply positive weights. The sector order is the first appearance of each source, followed by new targets. A self-link contributes two endpoints. Each endpoint consumes the supplied weight. Repeated edges remain distinct. At least two sectors are required. `--sort default` uses the circular order of the opposite endpoint with reversed duplicate ties on the receiving side. `asis` preserves file order within each group and `weight` sorts by descending weight with reversed ties. As in circlize, `o1` and `o2` report permutation entries in input order. Use the start and end columns for actual positions.

`--gap` sets the space between sectors in degrees, default 1. With disjoint source and target sets, `--big-gap` sets each of the two group gaps, default 10. The total gap must leave room for the sectors. The numerical comparison uses circlize with all sectors retained and two endpoints per self-link.

## Plot existing intervals

```sh
java -jar omicsmatic.jar flow-plots links --input pairs.tsv --sectors bounds.tsv --tracks bins.tsv --out intervals
java -jar omicsmatic.jar flow-plots circos --input links.txt --sectors karyotype.txt --tracks values.txt --out rings
```

The first command accepts tab-separated tables. Give all files a header and use the same coordinate convention throughout.

| File | Columns | Meaning |
| --- | --- | --- |
| pairs.tsv | `id source start1 end1 target start2 end2` | Two named sectors with one interval each. Point endpoints are allowed. |
| bounds.tsv | `sector start end` | One row per sector in plotting order. Use nonnegative starts and positive lengths. |
| bins.tsv | `track sector start end value` | Optional nonnegative values for positive-width bins. Each of up to 12 tracks has a separate maximum. The first is innermost. |

The second command reads whitespace-separated Circos data files without headers. Blank lines and full lines beginning with `#` are ignored.

* Supply `chr - identifier label start end color` records in the karyotype file. Sector identifiers are used as labels. Band records, supplied colors and display labels are ignored.
* Give either six columns `source start1 end1 target start2 end2` on one line or two consecutive lines `id sector start end` with the same ID. Single-line links get generated IDs in row order.
* Optional histogram data have columns `sector start end value`. A trailing style field such as `color=red,z=2` is counted and ignored on link and histogram rows. This subset reads data only. It does not evaluate configuration files, rules or external commands.

Both interval modes reject unknown sectors, reversed coordinates and out-of-bounds endpoints. There is no automatic clipping, coordinate conversion, assembly lookup or inferred chromosome length. The renderer draws narrow intervals as lines. Consult the coordinate tables for precision. Each circular plot includes `sectors.tsv` and `links.tsv`, plus `tracks.tsv` where applicable. Angles decrease clockwise from the right in chord and interval plots, with a rotation for disjoint chord groups. Circos input starts at the top. Angles differing by a full turn denote the same position.

## What was verified

The [offline verifier](flow-plots/verify.py) checks 12 layouts. The [R reference](flow-plots/reference.R) uses ggalluvial 0.12.6, ggplot2 4.0.5 and circlize 0.4.18 on R 4.6.1. These are comparison versions. The catalog separately records each paper's version. The numerical comparisons check ordering, values and positions. The native SVG renderer has its own typography and curves.

| Input | Result and limits |
| --- | --- |
| [P086](https://doi.org/10.1038/s41588-025-02419-4), Table 4 | 107 IDs form 38 paths from 25 type labels. Both 21, UMAP 13, RF 9 and None 64. Figure 3f has 24 visible blocks and different proportions. The paper describes 106 models. The verifier preserves the table rows. |
| [P165](https://doi.org/10.1038/s41588-026-02673-0), Tables 1 and 3 | 2,750 shared text labels yield 304 paths and 114,846 pair memberships. A label can occur in multiple pairs. The panel's Spearman weights are unavailable. This tests an independent count diagram. |
| [P073](https://doi.org/10.1038/s41588-024-02019-8), Supplementary Table 10 | The text reports 17 events. All 18 table rows are retained as unit weights across 13 distinct pairs. Three sorts were checked here and on an unequal-weight fixture. |
| [P073 released code](https://github.com/boxiangliulab/AIDA_phase1_sQTL/blob/81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure5/Figure5D.R#L89-L95) | The code connects supplied positions. The local joins for panel 5d were unavailable. The separate panel 5a table supplied 992 links across 22 sectors. The comparison uses each observed maximum as a plot bound only. |
| [P013](https://doi.org/10.1038/s41586-024-08333-9) and [P155](https://doi.org/10.1038/s41588-025-02389-7) | The catalog cites their circular plotting methods. Original figure configurations were unavailable. P155's printed version 4.4.36 remains unconfirmed. |
| [Circos 0.69-9](https://deb.debian.org/debian/pool/main/c/circos/) | The example karyotypes, legacy paired links and histogram yielded 45 sectors, 211 links and 271 bins. One link and 22 terminal bins exceed the supplied bounds. Only the verifier excludes them and records their coordinates. The native CLI rejects such input. |

Both alluvial orders agreed with R on the two public tables, with proportion errors under 10⁻¹². Maximum absolute angular error for the interval and histogram comparisons was below 6 × 10⁻¹³ degrees. **Original Perl Circos execution was skipped.** Required Perl modules were unavailable. The results establish input compatibility for the listed examples and numerical agreement with circlize. To run the original program separately, use a permitted installation with its documented Perl dependencies.

### Repeat the comparison

Use Python 3.11 or later and the listed R packages. Print the file names, public URLs and SHA-256 digests from the repository root.

```sh
python -B -c "import sys; sys.path.insert(0,'docs/literature/flow-plots'); import verify; print(verify.sources())"
```

Save each file in one folder under its listed local name. The verifier checks the original bytes. It reads the downloaded script and Circos archive as data. The only R program it runs is the local reference script. If the inputs or dependencies are unavailable, skip this comparison until they can be supplied.

```sh
python -B docs/literature/flow-plots/verify.py --source sources --jar omicsmatic.jar --java /path/to/java --rscript /path/to/Rscript --out verification.json
```
