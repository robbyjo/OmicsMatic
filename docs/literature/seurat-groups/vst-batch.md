# Select variable features across sparse RNA samples

Use `seurat-groups vst-batch` to rank variable features separately within each
sample and select a shared panel before integration. It reads the
[QC export](qc.md) directly. The count matrices stay separate. The command
does not normalize data for PCA, find anchors, integrate expression or assign
cell types.

**Check the sample list and the assay first.** QC can omit a sample when no
cells pass. Compare `retained.tsv` against the original sample sheet and review
`sample-qc.tsv`. Supply raw RNA counts. Log expression, residuals, scaled
values and integrated assays require different processing. The first field
in each gene file must use a consistent feature ID across all samples.

## Run locally

```sh
java -Xmx1600m -jar omicsmatic.jar seurat-groups vst-batch --datasets qc/retained.tsv --seurat-version 5.1.0 --nfeatures 2000 --integration-features 2000 --out batch --no-log --no-config
java -Xmx1600m -jar omicsmatic.jar seurat-groups integration-features --datasets batch/rankings.tsv --nfeatures 2000 --out replay --no-log --no-config
```

Choose `--seurat-version 5.1.0` or `5.6.0` explicitly for the batch. The
[single-layer command](features.md) accepts the same flag and still defaults to
5.6.0. In both profiles, `--span` defaults to 0.3 and `--clip auto` uses the
square root of the cell count in **each** sample. A positive numeric clip is
also accepted. The two size settings in the example are the defaults.
`--nfeatures` controls the per-sample rankings. `--integration-features`
controls the final panel.

The input is a UTF-8 TSV with this exact header and at least two datasets.
Relative paths resolve from the manifest's directory.

```text
dataset	file	genes	cells
A	A/matrix.mtx	A/genes.tsv	A/cells.tsv
B	B/matrix.mtx	B/genes.tsv	B/cells.tsv
```

Use the [QC sparse format](qc.md#run-a-batch), with one-based Matrix Market
coordinates sorted by column and then row. Duplicate positions, repeated
matrix paths, mixed modalities, incorrect dimensions and non-integral counts
fail the batch. Use distinct portable sample IDs. Cell barcodes may recur in
different samples. Supply at least two cells and enough varying genes for a
quadratic fit per sample. The limit is 100 million stored positive values per
sample. Allow memory for one sparse matrix, the corresponding compressed
arrays and the measured feature maps across samples.

**Java is the default.** For the R trend supply `--rscript` with the full
path to the Rscript executable. Only the variance trend is computed in R,
with `stats::loess` on nonconstant rows. No Seurat installation is needed
for either command. `--timeout` is per sample, in seconds, and defaults to
600 for R. The batch skips if the requested runtime is unavailable.

## Inspect results

* `sample-summary.tsv` reports cell and gene counts, nonconstant rows,
  clipping, local singular fits when available, recomputed rows and selected
  controls whose symbols start with `ERCC-`.
* `samples/<dataset>/statistics.tsv` has a row for each measured gene including
  rows outside the top list, with rank `NA`. `features.tsv` in each sample
  directory gives only the ordered selection.
* `rankings.tsv` locates every sample's statistics. Keep these directories
  together. The second example above recomputes the panel from the rankings.
  Changing its requested panel size does not refit any trends.
* At the top level, `candidates.tsv` explains measurement coverage, selection
  frequency, median rank and exclusions. Only features measured in all
  datasets are eligible. A measured, unranked feature can still qualify
  through other samples. The top-level `features.tsv` contains the ordered
  shared panel. Equal median ranks can depend on collation. Compare with R
  using C collation.

**Read WARNINGS.md and analysis-status.json.** For **SKIP3**, restore the
missing input or requested R installation where permitted. Otherwise leave
the batch skipped. For **FAIL2**, check the indicated sample, file order,
counts, version, options and trend diagnostics. Retry in a fresh directory.
An error in a later sample withholds results for the entire batch.

## What changes between versions

The [5.1.0 VST function](https://github.com/satijalab/seurat/blob/v5.1.0/R/preprocessing5.R)
uses [direct sparse standardization](https://github.com/satijalab/seurat/blob/v5.1.0/src/data_manipulation.cpp)
for every gene. Java visits each stored value in cell order, divides by the
expected standard deviation and clips the positive tail before squaring.
The contribution from implicit zeros is added last. The prior 5.6.0 profile
uses an accelerated calculation and repeats direct arithmetic near ties
and the selection cutoff. Both rank standardized variance in descending
order, retaining input order for ties. The
[shared panel](https://github.com/satijalab/seurat/blob/v5.1.0/R/integration.R)
uses selection frequency to find the cutoff. It orders the group above
the cutoff by median rank, then fills remaining slots from the tied group.

## R053 comparison

The [R053 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) reports
Seurat 5.1.0 and selection of variable and common features for 15 carotid
plaque samples. We used the [public counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260657)
with the R053 QC profile, literal `MT-` prefix and two policies for `ERCC-`
rows. VST, the layer representation, the two 2,000-feature settings, span
and clip are reconstruction choices. The methods leave these choices open.

**Check the annotation before biological interpretation.** The deposit
describes human samples and lists the mouse GRCm38 assembly. The reference,
the precise cell roster and the authors' feature panel remain unconfirmed.

Each fit selected 2,000 rows per sample and 2,000 shared features. Both
runs use the 5.1.0 standardization. The comparison changes
only the LOESS backend.

| ERCC rows | Cells | Measured rows across samples | Native sample positions changed | Native shared positions changed |
| --- | ---: | ---: | ---: | ---: |
| Included | 7,688 | 429,855 | 44 of 30,000 | 0 of 2,000 |
| Excluded | 7,606 | 428,745 | 36 of 30,000 | 3 of 2,000 |

The native trend selected the same members as the reference in all 30
lists and both panels. The largest scaled standardized variance difference
was below 6.54 × 10⁻¹³. With the R trend all four numerical fields and all
ranks agreed exactly. Differences between the two spike-in policies were
larger. They changed 82 cell decisions and replaced 36 panel members.
The panels shared 1,964 features. The inclusion panel contained 13 ERCC
controls. The count and variance calculations both depend on this choice.

The [reference script](../../../tools/literature/seurat_qc/vst_reference.R)
evaluates the two original R functions on sparse matrices using simple
single-layer accessors and independent R implementations of the two C++
variance routines. It uses R 4.6.1 and Matrix 1.7-5 for this comparison.
This checks numerical operations separately from a complete Seurat
installation. See [aggregate checks](vst-batch.json).

## Repeat the comparison

Use Python 3.10 or later, Java 17 or later, R and Matrix. Provide
`GSE260657_RAW.tar`, `preprocessing5.R` and `integration.R` under `sources`.
The [verifier](../../../tools/literature/seurat_qc/verify_vst.py) checks the
original SHA-256 digests. Add `--download` to retrieve missing files when
permitted. Choose a new output directory with several GB available.

```sh
python -B tools/literature/seurat_qc/verify_vst.py --java java --rscript Rscript --jar omicsmatic.jar --sources sources --out comparison
```

Inspect `comparison.json`. A replacement counts one selection outside the
reference list. A position changes when its ID differs. Scaled error is the
absolute difference divided by the larger of one and the absolute reference
value. Small LOESS differences can change the order of near ties. Review
both membership and rank changes, even when the shared list agrees.
