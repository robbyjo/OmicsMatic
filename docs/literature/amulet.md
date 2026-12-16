# AMULET statistical calling for human ATAC libraries

[To et al., Nature (R021), Methods, Doublet detection](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/)
report AMULET 1.1.0 for each library and removal at **q < 0.01**. They also
used ArchR. The public [AMULET release](https://github.com/UcarLab/AMULET/releases/tag/v1.1)
is tagged v1.1. The comparison uses the [tagged Python scorer](https://github.com/UcarLab/AMULET/blob/f45d1c4acedce020c0857d21752cbdb535d693c8/AMULET.py).
The exact study build and the authors’ calls remain unverified.

The Java command implements repeat inference and multiplet statistics from
precomputed overlaps. A positive call flags a candidate multiplet. Its
composition (including homotypic versus heterotypic) remains unknown.
Alignment, read counting, repeat-list preprocessing, genomic interval merging,
ArchR and final atlas filtering are outside this command.

## Start from binary region incidence

```sh
java -jar omicsmatic.jar amulet score --cells cells.tsv --matrix incidence.tsv --qrep 0.01 --q 0.01 --out calls
```

Supply tab-delimited files with headers. The first lists every called cell
including those with zero overlaps. Keep cell IDs and barcodes unique within
each library. Reusing the same IDs across libraries is supported.

```text
library	cell_id	barcode
L1	c1	AA-1
L1	c2	CC-1
L1	c3	GG-1
```

The second lists the positive entries of a binary union-region by cell
matrix. Use one row for each distinct library, region and cell combination.
Each region must represent the same merged interval across its library.
Start with preprocessed, merged loci of excessive overlap (normally more
than two reads). Every inferred repeat must remove a whole isolated union
region, leaving the remaining memberships unchanged by re-merging. Use
`counts` below if filtering changes the boundaries or memberships.

```text
library	region_id	cell_id
L1	r1	c1
L1	r2	c1
L1	r2	c3
```

AMULET tests each region’s occupied cell count against the mean over
regions. It removes regions with Benjamini–Hochberg adjusted q below
`--qrep`. It then tests each cell’s distinct retained region count against
the mean over **all cells**. Both stages use the strict Poisson upper
tail P(X > observed) and independent correction families within each
library. Only q strictly below `--q` flags a multiplet. Both cutoffs default
to 0.01. Values from 0 through 1 are accepted.

## Start from filtered counts

```sh
java -jar omicsmatic.jar amulet counts --counts filtered.tsv --out calls-from-counts
```

```text
library	cell_id	barcode	regions
L1	c1	AA-1	2
L1	c2	CC-1	0
L1	c3	GG-1	1
```

Use the **post-filter, re-merged** union-region count per cell.
Raw `OverlapSummary.txt` totals precede merging and are unsuitable.
This mode runs only the cell test and warns that the user must verify
the filtering. It cannot infer the number of original regions or repeats.

## Read results and resolve warnings

* `multiplets.tsv` reports the filtered counts, p, q and flag for each cell.
  `libraries.tsv` reports the sample sizes, regions, repeats, fitted cell means
  and calls. `regions.tsv` in score mode records every region test.
* **Check `analysis-status.json` and any `WARNINGS.md` before using results.**
  Review library depth and thresholds if every cell is flagged.
* **SKIP3** means a file is missing. Restore the input and use a fresh output
  directory. Both modes run in Java without Python or AMULET installed.
* **FAIL2** means the run failed. Check headers, duplicate pairs, library and
  cell membership, integer counts, thresholds and output paths. A library
  with no retained positive counts stops the whole run. The upstream tail
  at zero mean and zero counts gives zero and can label every cell. Resolve
  the input or filter issue and retry in a new directory.

## Repeat the source comparison

Python 3.11 with NumPy 1.23.5, pandas 1.5.3, SciPy 1.10.1,
statsmodels 0.13.5 and patsy 0.5.6 was used for comparison only.
The original code uses the deprecated `np.object` alias. Use an isolated
compatible environment for this check. The verifier downloads two
SHA-256-pinned source files. For an offline check, add `--provider DIR`
pointing to the original `AMULET.py` and `peakoverlap.py` files.

```sh
python docs/literature/amulet/verify.py --java java --jar omicsmatic.jar --work check-amulet --receipt amulet.json
```

Use a new workspace and receipt. An optional `--python` argument selects
the upstream interpreter. The verifier runs the unmodified provider
on synthetic isolated intervals in two libraries (45 cells and 225 union
regions). It checks region and cell probabilities, repeat decisions,
filtered counts, cell identifiers, multiplet calls, and failure handling.
The trials use (q, qrep) of (0.01, 0.01) and (0.05, 0.001).
These comparisons cover the statistical stages on synthetic data only.
