# Preparing annotation bins for FAME

`fame annotations` converts variant IDs and bin numbers into the annotation matrix used by the study's FAME executable. FAME reads one row per BIM variant and one column per additive component. Each variant belongs to exactly one bin. The interaction term uses the bin selected by `--gxg-bin`. [Study release](https://github.com/sriramlab/FAME/tree/cfdd03f241400ff9dc045370540204013d65fb99)

```text
omicsmatic fame annotations --bim cohort.bim --assignments trait-bins.tsv --out prepared
```

The assignment table begins with two column names, `variant` and `bin`. Assign every BIM ID once. Start bin numbers at zero and use contiguous values. Input rows may appear in any order. For a comparison of annotated and unannotated variants, give one group bin 0 and the other bin 1 according to the hypothesis being tested. Omitting `--assignments` creates a single genome-wide bin.

Supply `prepared/annotations.txt` to the fitting command with `--annotation`. Keep the original BIM order and check the per-bin counts in `prepared/bins.tsv`. The run manifest records the hashes of the BIM, assignment table when supplied, and resulting annotation matrix.

**If preparation fails**, open `WARNINGS.md` in the requested output directory. Correct a missing, extra or duplicate ID, or renumber a skipped bin, then rerun in a new directory. A missing input file returns exit code 3. Invalid assignments return exit code 2.
