# FusionMap human fusion reports

**Start with a single existing report.** Use `fusionmap filter` to review junction support, preserve or filter rows, and optionally compute seed reads per kilobase per million mapped reads (SRPKM). Use `fusionmap aggregate` for an explicitly supplied set of alternative cuts. Use `fusionmap compare` for paired gene intervals.

**Original caller execution is skipped.** [R006, Supplementary Methods, page 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7) includes FusionMap in a seven-caller ensemble. It occurs in 34 of 49 [displayed groups](fusion-reports.md). The listed [Mono 2.10.9](https://github.com/nch-igm/EnFusion/tree/82aeb7e95cbde33d0b60f525ed8a9287e492cc91#fusionmap) identifies a runtime. The FusionMap version remains unknown. The independent Java commands start after candidate generation and do not perform read alignment, rescue mapping or discovery. For those steps, obtain the appropriate upstream program, permissions and study settings separately.

## Check the report and warnings

Provide a tab-separated UTF-8 file, plain or gzipped, with the original header. The first field is FusionID. The next three columns must have the same sample prefix followed by `.UniqueCuttingPositionCount`, `.SeedCount` and `.RescuedCount`, respectively. Keep the remaining column names and order intact. Use positive one-based coordinates and unique IDs. Distinct positions may exceed seed count, but cannot exceed combined seed and rescued support in the accepted layouts.

* The [26-column layout](https://github.com/nch-igm/EnFusion/blob/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/test_data/test/fusionmap/results/FusionDetection.FusionReport.Table.txt) includes classification and flag columns. Check chromosome naming and the two positions if Distance disagrees with their absolute difference or with −1 for a cross-chromosome junction. An empty Filter field requires its tab.
* The [21-column layout](https://github.com/bioc/chimera/tree/a3c6b1fae1ef55f6adf3ef30907fb03518adb011/inst/examples) has SplicePattern before FusionGene and ends with FrameShift. In the pinned examples some gene fields contain lists of transcript identifiers. Preserve them. Verify the identifier mapping before any gene-level comparison. Do not treat the two layouts as interchangeable.

**Read WARNINGS.md and analysis-status.json first.** Diagnostics also appear on standard error. Some argument and destination errors occur before a directory can be written.

| Status | Action |
| --- | --- |
| SKIP3, exit 3 | Restore readable inputs or skip the analysis. |
| FAIL2, exit 2 | Check the column layout, membership, settings and paths. Retry in a fresh directory. |
| NO_RESULT, exit 0 | Check for empty inputs, all rejected rows, unresolved ties or no evaluable pairs. Do not infer biological absence. |
| completed, exit 0 | Check all warnings. Inspect the source hashes and settings in manifest.yaml and the counts in summary.tsv. |

## Filter and normalize

For the examples, download the four public files using [sources.json](fusionmap/sources.json) and its exact local names. Run from their directory with the executable JAR. The last command uses the example denominator from [Ge et al., 2011](https://doi.org/10.1093/bioinformatics/btr310) **only to check the arithmetic**. Replace it and the read settings with verified sample values before interpreting abundance.

```sh
java -jar omicsmatic-0.4.1.jar fusionmap filter --input FusionDetection.FusionReport.Table.txt --out original
java -jar omicsmatic-0.4.1.jar fusionmap filter --input FusionDetection.FusionReport.Table.txt --profile ge2011 --out historic
java -jar omicsmatic-0.4.1.jar fusionmap filter --input FusionDetection.FusionReport.Table.txt --profile land --exclude-flagged --out selected
java -jar omicsmatic-0.4.1.jar fusionmap filter --input mcf7.FMFusionReport --read-length 75 --mismatches 2 --mapped-reads 33000000 --out arithmetic
```

| Profile | Selection | EnFusion rows retained |
| --- | --- | ---: |
| `all` (default) | Preserve every valid row and the supplied flags | 32 |
| `ge2011` | At least one seed, one rescued read, two distinct positions, and either separate chromosomes or a distance greater than 5,000 bases | 6 |
| `land` | Canonical reported class, InFrame and Both exon boundaries | 14 |
| `all --exclude-flagged` | Empty Filter field | 26 |
| `land --exclude-flagged` | Both the annotation and empty-flag criteria | 13 |

The historical profile follows the strict distance wording in step 3 of the paper and uses the reported position count for distinct support. All 26 exclusions here have zero rescued reads. These settings describe a historical sensitivity check. The [optional QIAGEN annotation filters](https://qiagen.my.salesforce-sites.com/KnowledgeBase/KnowledgeNavigatorPage?categoryName=BioX&id=kA46N000000GmjMSAS) use the reported class fields. They require the 26-column layout, as does `--exclude-flagged`. That switch excludes **any** nonempty flag, including family and same-gene flags. Use it only when this is intended.

The retained report is `FusionDetection.FusionReport.Table.txt`. Row order and original field values are preserved with LF endings. `scores.tsv` contains every row with support, recomputed distance, splice motif, optional SRPKM and all exclusion reasons. The [vendor field guide](https://qiagen.my.salesforce-sites.com/KnowledgeBase/KnowledgeNavigatorPage?categoryName=BioX&id=kA46N0000008OPOSA2) distinguishes unique positions, seeds and rescued reads. The row sum of position counts does not measure distinct positions across events.

The motif check recognizes GT-AG, GC-AG and AT-AC. For legacy reports it also recognizes CT-AC, CT-GC and GT-AT in reverse orientation. In a modern report the check uses only the forward set. The land profile accepts CanonicalPattern, CanonicalPattern[Major] and CanonicalPattern[Minor]. Review any disagreement between the reported class and the computed motif flag. No class is silently changed.

SRPKM uses only seeds in the numerator. Supply the fixed read length, allowable mismatches and number of reads mapped before fusion alignment. The minimum end length defaults to 25 and can be set with `--anchor`. A read must span both minimum ends.

```text
adjusted length = read length − 2 × anchor + 1 + 2 × mismatches
SRPKM = seeds × 1,000,000,000 / (adjusted length × mapped reads)
```

Omitting normalization leaves SRPKM empty. The example gives adjusted length 30 and 1.010101… for a single seed. No sample depth is inferred.

## Aggregate verified fuzzy junctions

Only supply proposed alternative cuts for the same event with disjoint read support. The first line of `groups.tsv` must have the two columns `group` and `fusion_id`, separated by a tab. Include each report ID exactly once, using a different group for each independent event. To reproduce a simple identity check, give each of the 13 MCF7 rows its own group, copying its FusionID into both columns. Do not regroup a final report based on a shared gene or proximity alone.

```sh
java -jar omicsmatic-0.4.1.jar fusionmap aggregate --input mcf7.FMFusionReport --groups groups.tsv --out grouped
```

Within a group, chromosome order and strands must agree. The command uses the ranking in Ge et al., step 4. It first maximizes seeds, then rescued reads. An exact top tie yields TIE, an empty representative and all top rows in `members.tsv`. The group totals and optional SRPKM in the output `groups.tsv` include every member, even when the representative is unresolved. The software cannot test read independence, infer group membership or recover a distinct-position count across cuts. Synthetic tests exercise ranking and ties independently of the public examples.

## Check paired positions

```sh
java -jar omicsmatic-0.4.1.jar fusionmap compare --input Edgreen_fm.txt --intervals edgren.stat.detection.txt --add-chr --out concordance
```

The tab-separated interval file needs the columns `cell.line`, `location donor gene`, `location acceptor gene`, `truepositive` and `FusionMap`. Column order is flexible. Use one-based inclusive intervals such as `chr17:100-200` on the same assembly as the report. The switch `--add-chr` prefixes report contigs only for comparison. Omit it for already prefixed names.

The two endpoints can match the two intervals in either order. A hit satisfying both orientations counts once. `hits.tsv` gives the original report row, ID, order and coordinates. `comparisons.tsv` preserves every interval row. Empty or NA intervals give MISSING. Invalid ranges give MALFORMED. Both are UNCHECKED. A literal NA in the FusionMap **result** column means no reported hit, while the exact pair label indicates a reported hit. Other spellings are UNCHECKED. Check DIFFERENT rows for naming, assembly, sampling or method differences.

In the pooled example, the comparison agrees with all 25 evaluable entries in the reference table. Seven calls overlap four pairs and 21 pairs have no overlap. Row 8 lacks an interval and row 16 contains an invalid range. Both remain unaltered. These are coordinate comparisons only. The examples cannot establish assembly equivalence, biological accuracy or the cell line of a pooled junction.

The pooled and MCF7 examples contain 69 and 13 rows. All 13 MCF7 IDs also occur in the pooled report. Four have different support counts. Keep the files separate and avoid adding their counts.

## Repeat the verification offline

Place the four pinned files in `inputs`. With Python 3.11 or later and the JAR in the current directory, run from `docs/literature`.

```sh
python fusionmap/verify.py --java java --jar omicsmatic-0.4.1.jar --inputs inputs --out check.json
```

The [independent verifier](fusionmap/verify.py) checks the source lengths and SHA-256 hashes, nine report selections, row scores, arithmetic, synthetic fuzzy groups, exact interval hits and shared IDs. Restore missing inputs on SKIP3. Check file revisions, diagnostics and the new output path on FAIL2. The public reports are method controls separate from R006.
