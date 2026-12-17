# mastR 1.8.0 pseudobulk aggregation for R008

The [Nature Genetics study](https://doi.org/10.1038/s41588-025-02351-7)
reports that [mastR 1.8.0](https://bioconductor.org/packages/3.21/bioc/html/mastR.html)
aggregated 892,296 LuCA cells into 2,215 pseudobulks across 14 cell types.
Each retained sample had more than 50 cells. The upstream comparison is
inclusive, so this command defaults to `--min-cells 51`. The upstream
matrix function itself defaults to zero.

The [released study scripts](https://github.com/tznaung/NSCLC_SpatialOmics/tree/7cb78392967696fc5a6ec44d05e687a11052f94f/scripts)
contain no call to `pseudo_samples`. The grouping columns, maximum size, seed
and aggregation options for those 2,215 samples remain unconfirmed. Choose
the grouping variables from your experimental design. For example, use
patient and cell type to keep donors separate. The Java implementation
covers the count aggregation step. Validation uses synthetic matrices and
does not establish a reproduction of the LuCA cohort or downstream models.

## Run

Replace `omicsmatic.jar` with your packaged JAR and choose a new output
directory. No R installation is needed for analysis.

```sh
java -jar omicsmatic.jar mastr pseudobulk --cells cells.tsv --counts counts.tsv --out bulk
java -jar omicsmatic.jar mastr pseudobulk --cells cells.tsv --matrix counts.mtx --genes genes.tsv --out sparse-bulk
```

* `cells.tsv` begins with a unique `cell` column. **Every subsequent column
  defines the grouping.** Leave out unrelated annotations. Use complete
  ASCII labels and unique headers. Reserve `pseudobulk` and `n_cells` for
  output. Grouping uses character values, C sorting and R interaction order
  with the first column varying fastest. Sample IDs join levels with dots
  and add a one-based suffix such as `P1.T_1`. Ambiguous joins are rejected.
* Wide TSV input starts with `gene`, followed by all cell IDs in the same
  order as the cells table. Provide unique gene IDs and nonnegative integer
  counts. Each count and sample sum must be at most 2^53. Only count fields
  support `NA`. Sums and means omit missing observations. An all-missing
  sum is zero and an all-missing mean is `NaN`.
* Sparse input is a genes-by-cells Matrix Market `coordinate integer general`
  file with one-based coordinates, sorted by row then column or column then
  row, with no duplicates. Implicit values are zero. Match the `gene`
  column of the genes table to matrix rows and the cells table to matrix
  columns by position. Memory for the sum array is about eight bytes per
  gene per pseudobulk plus row overhead. The wide reader streams genes.

The default is an unscaled sum with no splitting. For scaled averages,
use `--fun mean --scale 100`. The default mean multiplier is 1.
Choose `--min-cells` of at least two and retain at least two genes and
two pseudobulks to avoid dimension loss in the upstream matrix method.

To split large groups, supply both `--max-cells` and `--seed`. For example,
`--min-cells 51 --max-cells 100 --seed 42` draws cells without replacement
while more than 100 remain. The draw size truncates an R uniform draw
between the bounds. Equal bounds specify a fixed size. Remaining cells
keep input order. A final remainder smaller than the minimum is excluded.
The sampler uses R Mersenne-Twister with rejection sampling and supports
random splits of groups up to two million cells.

## Inspect the result

* `pseudobulk.tsv` contains genes by sample. `samples.tsv` lists sample IDs,
  cell counts and grouping fields in expression column order.
* `membership.tsv` preserves every cell in input order and gives its sample,
  position within that sample and retention status. Inspect `below_minimum`
  rows and warnings before downstream analysis.
* **SKIP3** means a required file is missing. Restore the named file.
  **FAIL2** means an invalid input or setting prevented aggregation. Check
  dimensions, identifiers, ordering, counts and group sizes. See the
  terminal diagnostic and, once a run directory exists, `analysis-status.json`
  and `WARNINGS.md`. Failed and skipped analyses publish no result tables.
  Retry using a fresh output path.

## Compare with upstream

Download the [Bioconductor 3.21 source archive](https://bioconductor.org/packages/3.21/bioc/src/contrib/mastR_1.8.0.tar.gz)
for validation only. SHA-256 must be
`8564fda9d303116b134153c6cb2037ef59300fb823d35a9ccbf2e86117c3ec9b`.
Use Python 3, Java and R with Matrix available. Choose new work and
receipt paths.

```sh
python docs/literature/mastr/verify.py --java java --jar omicsmatic.jar --source mastR_1.8.0.tar.gz --rscript Rscript --work check-mastr --receipt check-mastr.json
```

The harness evaluates the unmodified matrix method and `pseudo_sample_list`
from `R/pseudo_samples-methods.R` in that archive. It compares cell draws,
discarded cells, sample metadata, axis order and all counts or means across
eight wide and sparse runs. Sums must agree exactly, missing means must
match and finite means have a maximum absolute tolerance of 1e-10. Two
additional checks exercise missing and invalid input files. The receipt
includes the JAR, source and verifier hashes and the R and Matrix versions.
