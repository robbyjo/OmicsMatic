# Protein inference from identified numeric evidence

[P044](https://doi.org/10.1038/s41586-024-08307-x) used Spectronaut X.
This independent Java implementation starts with corrected, locally normalized
fragment areas and supplied confidence values. It covers protein grouping,
peptide intensity sums, the two 1% cutoffs and sample volume adjustment.
It does not read raw spectra, identify peptides, correct interference, train
mProphet, estimate q values, or reproduce the vendor's internal software.

## Run in two passes

Use UTF-8 tab-separated files and a new output directory per run. Use
case-sensitive opaque IDs beginning with a letter, digit or underscore.
Remaining characters may also include period, colon, pipe, plus, slash or
hyphen. Reserve `NA` for explicit missing values.

```text
sample	peptide	proteins	precursor	precursor_q	fragment	area
s1	p1	A;B	c1	0.01	f1	3
s1	p1	A;B	c1	0.01	f2	5
s1	p2	A;B;C	c2	0.002	f1	4
s1	p3	C	c3	0.005	f1	6
```

```sh
java -jar omicsmatic.jar protein-inference group --input evidence.tsv --out groups
```

Use the actual JAR name in place of `omicsmatic.jar`. Each peptide needs
one consistent set of candidate proteins across the experiment. Each precursor
maps to one peptide. Each sample and precursor must have a single q and unique
fragment IDs. Filtered-out rows still undergo these checks. Input areas are
nonnegative and linear. Do not repeat an already summed area on each fragment.

Open `groups/required-q.tsv` and match **independently supplied protein-group
q values** to its keys. If group definitions differ, reconcile them upstream.
Never use the best member's q, a precursor q or a made-up zero. For the example,
the following are synthetic group values in `q.tsv`.

```text
sample	protein_group	q
s1	A;B	0.004
s1	C	0.008
```

The design in `design.tsv` sets one positive, multiplicative factor for each
sample. Supply the factor appropriate to the experimental volume convention.
Design row order sets the output column order.

```text
sample	volume_factor
s1	2
```

```sh
java -jar omicsmatic.jar protein-inference quantify --input evidence.tsv --design design.tsv --protein-q q.tsv --shared unique --out quant
```

The example reports 16 for A;B and 12 for C. The shared area of 4 is
excluded. Both groups have equal support, so the razor policy would also
exclude it.

## Decisions to review

1. Use precursor q ≤ 0.01. Across all samples, group proteins with identical
   observed peptide sets. Use the greedy cover principle described by
   [Zhang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2810678/).
   Select the group covering the most remaining distinct peptide IDs, then
   repeat until every peptide is covered. Each peptide has weight one,
   independent of area, fragment count and the number of samples.
   Review overlapping ties in `groups.tsv`. Sorted group ID breaks ties.
   This heuristic need not find the smallest possible cover.
2. `--shared unique` counts peptides with exactly one selected group.
   `--shared razor` also allocates a shared peptide when one selected group
   has strictly more distinct peptides across the experiment than every
   other candidate. Ties are excluded. See `assignments.tsv`. These
   grouping and allocation conventions are explicit implementation choices.
   The paper does not establish how Spectronaut X resolved each ambiguity.
3. Sum fragment areas over passing precursors for each peptide, then sum
   the assigned peptides for each sample and group. Multiply by the volume
   factor once. Protein q > 0.01 or `NA` excludes the cell without moving its
   area to another group. A missing required row fails validation.
4. Inspect `quantities.tsv` before using the linear matrix in
   `protein-groups.tsv`. Unobserved, unassigned and excluded cells are
   `NA`. Measured zeros are retained. An all-missing matrix has a warning.

**SKIP3** means a named input is unavailable. Restore it or skip the analysis.
**FAIL2** means the analysis failed. Inspect `WARNINGS.md` and
`analysis-status.json`, fix the cited issue and use a fresh output directory.

## Independent checks

`protein-inference ratios --input ratios.tsv --out audit` takes a unique
`row_id`, a positive linear `fold_change` and a finite `reported_log2`.
It recalculates log base two and flags absolute differences above 0.000001.

The [verifier](protein-inference/verify.py) uses Python 3 and openpyxl.
It can read a local copy of [Figure 3 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC11711094.1/41586_2024_8307_MOESM7_ESM.xlsx)
in the source directory or read the checksum-pinned workbook into memory.

```sh
python verify.py --source input-directory --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

The verifier independently enumerates all 343 nonempty membership patterns
for three peptides and three possible proteins and compares both allocation
policies. Figure 3d supplies 550 paired tissue FC and logFC values. That
comparison tests only the log transformation. The figure workbook lacks the
fragment assignments and group q values needed for an experimental replay.
