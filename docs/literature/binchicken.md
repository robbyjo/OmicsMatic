# Bin Chicken 0.9.6 sample selection

The [P054 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/#Sec33) used Bin Chicken to select similar samples for the Danish atlas. The native Java command implements the ranking from a prepared unbinned profile table. It needs no external program.

## Use the command

```sh
java -jar omicsmatic-0.4.1.jar binchicken neighbors \
  --input unbinned.otu_table.tsv --samples read_size.csv \
  --min-sequence-coverage 10 --max-recovery-samples 10 --out results
```

Supply plain UTF-8 or gzip files with the following layout. Use a new output directory.

* `--input` takes the prepared tab-separated profile table used by the [original table calculation](https://github.com/AroneyS/binchicken/blob/v0.9.6/ibis/workflow/scripts/target_elusive.py#L17-L88). Include the named columns below. The two key fields are compared as exact strings. A blank last field still needs a tab. Only gene, sample, sequence and coverage contribute to the score.
* `--samples` takes the headerless two-column CSV used for sample names and nonnegative integer read sizes. Use unique, unquoted names without commas or surrounding whitespace.
* Optional `--coassembly-samples-list` takes one exact sample name per line. It restricts the focal samples reported. All samples can still be selected as neighbors.

These synthetic rows use categorical feature IDs in the sequence field.

```tsv
gene	sample	sequence	num_hits	coverage	taxonomy	found_in
g1	A	f1	1	2	Root	NA
g1	B	f1	1	2	Root	NA
g1	C	f1	1	9	Root	NA
```

```csv
A,300
B,100
C,200
```

At the default threshold, A and B each qualify with C. They share one qualifying target with one another even though 2 + 2 does not exceed 10. All three result rows contain A, B and C. With a two-sample limit the choice between two tied neighbors is reported for each row.

## Interpret the results

The paper's [analysis example](https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md#L11-L15) uses one sample per group and a ten-sample selection limit. The implementation follows the [pinned release](https://github.com/AroneyS/binchicken/tree/842e8c2b87ac8e1e44fddadbe3a7e0c2d6158ff7) for this mode.

1. An exact sample name wins. Otherwise strip one terminal `_1`, `.1`, `_R1` or `.R1` and try again. Unmatched rows are excluded with a warning.
2. Each distinct gene and feature pair defines a target. For that target, a sample qualifies if one of its rows and a row from another sample have a combined coverage **strictly above** the threshold. The [CLI default](https://github.com/AroneyS/binchicken/blob/v0.9.6/ibis/ibis.py#L997-L1005) is 10. Duplicate rows cannot add votes. Java tests the peak coverage and counts distinct qualifying endpoints, avoiding a table of every row pair.
3. The [ranking](https://github.com/AroneyS/binchicken/blob/v0.9.6/ibis/workflow/scripts/cluster_graph.py#L215-L285) uses the number of distinct qualifying targets shared between samples. Read sizes affect result order only. Candidates with zero overlap are omitted. A focal sample with no qualifying target produces no row.
4. **The limit includes the focal sample.** With the default of ten, there are at most nine other names. The final comma-separated names are in alphabetical order. Use `matches.tsv` for the selected neighbors in score order.
5. Results sort by decreasing number of targets and increasing read size. Java resolves remaining ties by ascending UTF-8 name. The original source has no final tie key for either ordering. Compare rows by sample name because numeric group IDs can change within ties.

| File | What to check |
| --- | --- |
| `elusive_clusters.tsv` | Six upstream fields for the focal sample, group length, target count, size, selected names and group ID |
| `matches.tsv` | Each selected nonself neighbor and its shared-target count |
| `ties.tsv` | All selected and unselected candidates tied at a split cutoff |
| `summary.tsv` | Excluded rows, suffix matches, distinct and retained targets, result rows and cutoff ties |
| `WARNINGS.md`, `analysis-status.json`, `manifest.yaml` | Diagnostics, effective settings and input and output checksums |

**WARNING.** Check cutoff ties before using the selected names. Equal scores can yield different members between runs of the original release. A missing focal row can also reflect a sample-name mismatch. Check the counters before treating a result as empty.

**SKIP3** means an input or path was inaccessible. Restore readable files and check output permissions. **FAIL2** means the analysis failed. Review the message on standard error, input fields, sample list and numerical options, then choose a new output directory. Neither exit publishes a partial selection.

## Verification and limits

The [sources file](binchicken/sources.json) pins the original code, small software fixtures and checksums. To run the [comparison](binchicken/verify.py), use Python 3.10 and Polars 0.19.7. From the pinned Git tree, place each source file listed under `sources` into one directory using its basename. The verifier checks their hashes before loading the original modules.

```sh
python -I -B docs/literature/binchicken/verify.py --source pinned-files \
  --jar build/cli/omicsmatic-0.4.1.jar --out comparison.json
```

The comparison uses both original Python table stages. It checks the output schema, per-sample totals, score ordering, shared counts, selected names, ties, membership limits and diagnostics. The 17 comparisons include the original example profiles, boundary cases, six seeded panels and a synthetic 10,042-sample panel. The last case tests scale only. No original study selections were available for comparison.

This command starts at the unbinned table. It does not prepare profiles, choose the upstream reference-handling mode or process raw reads. It covers the reported singleton ranking operation, without multi-sample group formation or downstream analysis. The atlas's later abundance summaries use a different input profile and cannot establish the original selection.
