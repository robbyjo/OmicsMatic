# SafFire display for existing human comparisons

[P235](https://doi.org/10.1016/j.ajhg.2024.06.007) used [SafFire](https://github.com/vollgerlab/SafFire) for visual review of regional contiguity and possible misalignments in human haplotypes. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/) names the software without a version. This native Java command uses the public source snapshot from 15 November 2022, available at the time of the paper. It draws one static comparison from existing measurements. No additional runtime or internet connection is needed to draw a plot.

**Check the diagnostics before interpreting the display.** SKIP3 indicates a missing input. Restore the local summary. FAIL2 indicates invalid data, an empty selection or a command error. Check the console and, when created, `WARNINGS.md` and `analysis-status.json`. Correct the named problem and rerun in a fresh output directory. Even on success, inspect the warnings about substituted identities, excluded observations and limits of the displayed scale.

## Plot an existing summary

```sh
java -jar omicsmatic.jar saffire plot --input summary.tsv --reference chr11 --out overview
java -jar omicsmatic.jar saffire plot --input summary.tsv --reference chr11 --query chr11 --from 1000000 --to 14000000 --out detail
```

Use the installed JAR filename. The examples refer to the [public human demonstration summary](https://github.com/vollgerlab/SafFire/blob/585f5ba5b471b783237121da138afe7851f3bccf/datasets/alignment-tables/GRCh38_to_CHM13_v1.1.tbl). The second example illustrates selection, independent of the study's original view. Open `plot.svg` locally and hover a ribbon to see its row, intervals and displayed identity.

Use a UTF-8 tab-separated table with a header. Files ending in `.gz` are decompressed. The leading hash in the first column name is required. The command ignores unused columns in the published format.

| Columns | Values |
| --- | --- |
| `#reference_name`, `query_name` | Anonymous human display labels, 1–80 characters, beginning with an ASCII letter, digit or underscore. Later characters may also include dots, colons, plus or minus signs and vertical bars. Reserve NA for missing values. |
| `reference_start`, `reference_end`, `reference_length` | Integer start, end and total length. Require 0 ≤ start ≤ end ≤ length. Lengths must be positive. |
| `query_start`, `query_end`, `query_length` | Same bounds, in increasing coordinate order for both orientations. |
| `strand` | `+` for forward or `-` for reverse. |
| `perID_by_events` | Supplied percent identity from 0 through 100, subject to the historical exceptions below. |
| `matches`, `mismatches` | Nonnegative integer counts. Their sum determines whether the row has any observations. |

Integer fields must fit a signed 32-bit value. Supply `--reference` if the table contains more than one reference. Omit `--query` to show all queries. Specify both window boundaries or neither. The window uses the unshifted reference scale, with start included and end excluded. It must intersect an eligible reference span.

## Reading the numbers

- [Identity parsing](https://github.com/vollgerlab/SafFire/blob/585f5ba5b471b783237121da138afe7851f3bccf/lib.js#L186-L210) replaces blank, NA and the literal string `0` with 100. The token `0.0` remains zero. Rows with zero combined counts, zero remaining identity or a span of at most one base on either side disappear. Check fallback counts before interpreting a dark ribbon.
- [Layout](https://github.com/vollgerlab/SafFire/blob/585f5ba5b471b783237121da138afe7851f3bccf/SafFire.js#L10-L89) orders tracks by earliest reference start. The initial domain ends at the larger of the reference length and the largest query end plus one million. The initial offset is zero when calculating that domain. The plotting area uses x coordinates 40 through 1160. For a short reference, supply both window boundaries to see detail at an appropriate scale.
- [Centering](https://github.com/vollgerlab/SafFire/blob/585f5ba5b471b783237121da138afe7851f3bccf/lib.js#L114-L134) shifts each query by the difference between the mean reference and query midpoints. Both means use query span widths as weights. The [window calculation](https://github.com/vollgerlab/SafFire/blob/585f5ba5b471b783237121da138afe7851f3bccf/SafFire.js#L380-L417) includes a ten-million-base margin on each side for centering. The plot clips the resulting geometry to the selected domain.
- [Ribbons](https://github.com/vollgerlab/SafFire/blob/585f5ba5b471b783237121da138afe7851f3bccf/SafFire.js#L111-L157) join endpoints using cubic curves. Reverse rows exchange query endpoints and use orange. Forward rows use blue. Opacity ranges from 0.5 to 0.7 with displayed identity. The lower identity axis starts at the greater of 89% and the minimum. A constant domain uses the midpoint. The scales use the whole eligible selection before windowing. Check the tables when the axis is reversed, off scale or constant.
- `summary.tsv` separates input, selected exclusions, eligible rows, padded rows drawn and direct overlaps. `tracks.tsv` gives offsets and extents. `ribbons.tsv` gives one row per padded observation with the source row number, oriented endpoints, identity and opacity. Full query labels are retained there even when shortened or hidden on a dense plot.

## Independent check

The optional [verifier](saffire/verify.py) uses Python 3 and Node.js with D3 7.9.0. Use an existing Node.js installation or install it only where permitted. If unavailable, skip this independent comparison. Java plotting remains available.

```sh
python verify.py --source local-folder --java /path/to/java --jar /path/to/omicsmatic.jar --node /path/to/node --out new-report.json
```

The verifier reads the pinned files from the source folder or fetches missing files into temporary storage. It verifies SHA-256 digests before running the original JavaScript numerical functions. A small collector records the SVG attributes in place of a browser. The check compares the two paths per retained observation, including every Bézier control point, axis height, color, opacity, track order and offset. The zoom test passes an explicit numeric domain to the scale.

On the public example, 24 full views yielded 1,745 ribbons, including 415 reverse observations. A separate named query yielded 174 ribbons and an explicit window yielded 19. All 44,864 numerical comparisons across the 26 views agreed exactly in the Windows test. The verifier allows an absolute tolerance below 10⁻⁸.

The comparison covers static geometry. It excludes browser interaction, remote data retrieval by the plot, annotations, assembly generation and automated quality judgments. The demonstration table is separate from the authors' cohort. The original P235 visual decisions remain unverified.
