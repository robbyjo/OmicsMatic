# rbcor for signed LD matrices

[R042, Statistical fine mapping](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) describes regional LD estimation with LDstore in UK Biobank participants of European ancestry. The authors used overlapping 3 Mb windows, imported signed LD in R with rbcor, then passed selected LD to SuSiE. Their [LDstore preparation](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/blob/238fe6707894ed29215994c4413a0a67cc9cc64f/code/fine_mapping/02_ldstore_prep.R) defines the ordered variant file. Their [fine-mapping script](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/blob/238fe6707894ed29215994c4413a0a67cc9cc64f/code/fine_mapping/04_finemap_locus.R#L180-L225) reads a complete matrix and applies the same selection to its two axes.

Both commands use the Java [BCOR reader](../../src/main/java/org/jlinalg/genetics/BcorMatrix.java). They support standard LDstore `bcor1.1` with implicit unit diagonal and all four compression widths. No R installation is needed to run either command. Extended `bcor1.x` with stored diagonals is outside this reader. The commands do not estimate LD, fit SuSiE or reproduce the original restricted cohort.

## Warnings and required actions

* **SKIP3** means an input file is unavailable. Restore it and retry with a new output directory.
* **FAIL2** means input or execution failed. Check BCOR version and integrity, numeric options, index bounds, column names, variant order and allele orientation. Do not reuse partial output.
* **Exit 0 can have warnings.** Check `analysis-status.json`, any `WARNINGS.md`, the shape, axes and exclusion table before using LD. Dense and packed output retain missing correlations as `NA`. Sparse output omits missing correlations along with small values, as in rbcor. Use dense output to locate missing values. A packed request can fall back to a different shape.
* Signed correlations depend on the coded allele. Verify the assembly and cohort independently. A reversed allele pair does not match. Other than numeric chromosome parsing the command never changes the identifiers or swaps alleles.

## Select a study locus

```sh
java -jar omicsmatic.jar rbcor locus --bcor region.bcor --z region.z --gwas study.tsv --model cohort --lead 5000000 --window 500000 --maf-limit 0.001 --out locus
```

Supply a single-chromosome, space- or tab-delimited `.z` file with a header containing `chromosome position allele1 allele2`. Extra fields such as `rsid` are allowed. Provide one row per BCOR variant in the original order. Numeric chromosome codes such as `1`, `01` and `chr1` compare equally. The command checks the positional and ordered allele correspondence assumed by the script, including rows outside the target window.

Export the relevant summary columns as tab-separated text. Both models require `CHROM`, `GENPOS`, `ALLELE0` and `ALLELE1`. Coordinates and chromosomes are positive integers, with optional `chr` prefix on chromosomes. Choose the model explicitly.

| Model | Other columns | Frequency | Effect |
| --- | --- | --- | --- |
| `cohort` | `A1FREQ`, `BETA` | A1FREQ | BETA |
| `meta` | `AC`, `N`, `Effect` | AC / (2 × N) | Effect |

The window is inclusive in base pairs around the lead. The smaller of the frequency and its complement must strictly exceed `--maf-limit`. Missing frequencies, missing N in meta mode and missing effects are ineligible. Empty fields, `NA` and `NaN` indicate missing values. Nonmissing N must be a positive integer. Eligible matches must be unique on chromosome, position and ordered alleles. The output preserves `.z` order even if the summary rows are permuted.

Inspect `selection.tsv` for the original index, study variant label, status, MAF and effect. `no-eligible-match` includes absent variants, allele mismatches and frequency exclusions. `dense.tsv` contains the selected square matrix. Its axes follow the retained labels. A single retained row produces a 1 × 1 matrix. A selection with no usable row fails.

## Read the matrix or a subset

```sh
java -jar omicsmatic.jar rbcor read --bcor region.bcor --out all
java -jar omicsmatic.jar rbcor read --bcor region.bcor --snps rows.txt --snps2 cols.txt --out subset
java -jar omicsmatic.jar rbcor read --bcor region.bcor --format sparse --threshold 0.1 --out sparse
java -jar omicsmatic.jar rbcor read --bcor region.bcor --snps keep.txt --format packed --packed-threshold 1 --out packed
```

Index files contain one positive, one-based matrix index per line with no header. Repeats and order are preserved. Without a list both axes use all variants. With one list dense and sparse modes select **columns only**. With two lists the first selects rows and the second selects columns. To select the same subset on both axes of a dense matrix, pass the same file twice.

* `dense.tsv` is headerless, one matrix row per line.
* `sparse.tsv` has one-based row, column and signed correlation fields. It keeps cells where the absolute correlation strictly exceeds the nonnegative threshold, default 0.
* `packed.tsv` contains the upper triangle including the diagonal, one value per line in R column-major order. With one list, packed storage uses that list on **both** axes. A size below the packed threshold (default 1,000) or a second list triggers rbcor's dense fallback and its axis rules.

All modes write `variants.tsv` containing every source variant in file order, `axes.tsv` mapping each output row and column to a source index, and `shape.tsv` recording the sample count, dimensions, actual format, stored values and missing count. In packed output the missing count refers to the stored triangle.

## Reproduce the comparison

The article names rbcor without a release. The comparator targets [rbcor 1.0.0](https://github.com/mkanai/rbcor/tree/7b433dd19a729e0eab117e6da616faf440ef09d6). Use Python 3.11+ with assertions enabled, R with Matrix and Rcpp, and a local R library containing that package. For source installation use the pinned checkout with the required compiler and RcppArmadillo. The [R-universe package](https://mkanai.r-universe.dev/rbcor) also supplies binaries. Confirm the version, source revision and example hash when using a rebuilt package.

```sh
python rbcor/verify.py --java /path/bin/java --jar omicsmatic.jar --rscript /path/bin/Rscript --provider /path/to/R-library --work new-check --receipt rbcor-check.json
```

The verifier calls [reference.R](rbcor/reference.R) against the package example `extdata/data.bcor` (55 variants, 5,363 samples, SHA-256 `c5acdffe73d8291d583170a41840f25750bec83275cfa9a0e8e5e8a246916893`). It also checks controlled compression and missing values, repeated and reordered indices, packed fallback, and an independent R selection on synthetic phenotype rows for both study models. The comparison covers 6,803 matrix entries in 13 cases, all example metadata, axis order, and exits 0, 2 and 3. The expected packed fallback warning is intentional. Validation on Windows used R 4.6.1 with a binary built on 4.6.2, which issued a build-version warning.
