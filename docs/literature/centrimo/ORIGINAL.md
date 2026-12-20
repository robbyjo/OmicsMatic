# Original CentriMo

`centrimo analyze-original` invokes the user's MEME Suite CentriMo **5.5.9** installation. The runtime and report templates must be available separately under terms appropriate for the user's work. For precomputed sites or histograms, use the [Java enrichment command](NATIVE.md).

## Inputs

Specify `--sequences FILE` for observed FASTA regions, `--motifs FILE` for supplied MEME-format motifs and `--out DIR` for a new output directory. Use `--exe PATH` to select the executable if `centrimo` is unavailable on the search path. The adapter checks the reported version before analysis.

The default tests central enrichment. `--local true` also considers off-center regions. Optional `--control FILE` supplies a control FASTA, and `--background FILE` supplies a background model. These inputs have different roles. `--motif-ids FILE` accepts one distinct literal ID per line without whitespace or wildcards. See `centrimo --help` for score and region options. The original command uses `--ethresh` for its E-value cutoff.

## Results and diagnostics

Check `analysis-status.json` and any `WARNINGS.md`. A successful run retains `centrimo.tsv`, `site_counts.txt` and `centrimo.html`. Their reported motif IDs must agree. The original site-count report contains motif blocks. To use the Java histogram input, extract one motif into the ordered TSV format described in the companion guide.

**Exit 0 with no reported motifs** is a valid outcome when none passes the reporting threshold. Review retained sequence counts, skipped lengths, motif selection and thresholds before interpreting it.

**Exit 3** means an input or executable is unavailable. Restore readable files and verify executable permissions. **Exit 2** includes invalid options, empty inputs, version mismatch, timeout, upstream failure and incomplete reports. Inspect `runtime-probe.log` for the version check or `upstream.log` for analysis diagnostics when available. Correct the cause and retry in a new directory.
