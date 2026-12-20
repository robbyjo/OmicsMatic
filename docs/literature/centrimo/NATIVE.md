# CentriMo enrichment from observed positions

`centrimo enrich-sites` tests the positions of the best observed sites for one motif in equal-length sequences. It runs entirely in Java. For scanning FASTA with supplied motifs, see [Original CentriMo](ORIGINAL.md).

```sh
java -jar omicsmatic.jar centrimo enrich-sites --sites sites.tsv --sequence-length 200 --motif-width 12 --out regions
```

Use a new output directory. Input tables are UTF-8 TSV, plain or gzip-compressed with a `.gz` suffix. Use the same motif, sequence length and scoring convention for both groups.

## Choose one input format

**Site rows.** Supply `--sites FILE` and optionally `--control-sites FILE`. Both require this exact header.

```text
sequence_id	start	strand	score
```

Group rows by sequence ID. The one-based leftmost start must be between 1 and B, where B = sequence length − motif width + 1. Use `+` or `-` for strand and a finite score. Each sequence/start/strand combination must be unique. Each sequence meeting `--min-score` (default 5, inclusive) contributes one unit split equally among its highest-scoring ties. `--flip true` reflects minus-strand positions about the midpoint.

**Histogram.** Supply `--counts FILE --total-sites N` with columns `position` and `primary`. For controls add a third column `control` and specify `--control-total-sites N`. Include all B bins in order from −(B−1)/2 through +(B−1)/2 in unit steps. Counts can be fractional and must sum to the supplied eligible sequence totals within rounding tolerance. Use full precision near decision boundaries. Omit `--sites`, `--control-sites`, `--min-score` and `--flip`.

## Interpret results

The default tests centered windows. `--local true` also tests other centers. `--min-region` and `--max-region` use attainable bins and exclude the full width. Limits are five million bins and two million tested windows.

`site_counts.tsv` gives the histogram and `summary.tsv` gives denominators and test counts. `regions.tsv` lists retained nonoverlapping regions and `best.tsv` gives the strongest. The upper-tail test retains fractional counts. The optional one-sided Fisher comparison rounds successes separately in each group. Probabilities and E-values use natural logs. Set `--motif-count` to the number of motifs tested (default 1). The E-value cutoff defaults to 10.

Check `analysis-status.json` and any `WARNINGS.md`. **Exit 0 with header-only region tables** can mean no qualifying sites, no testable windows or no passing region. **Exit 3** requires restoring a missing input. **Exit 2** requires correcting the options, row layout, positions or totals before retrying.
