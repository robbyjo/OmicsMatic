# Native study tables from pandas analyses

The Java command `pandas-tables` implements the specific table calculations below. Use it with the matching input schemas. It does not interpret Python programs. For support counting on a new cohort see [DeStruct joint review](../destruct/README.md). To count IBD segments on an existing map see the P209 example below.

**Check WARNINGS.md and analysis-status.json first.** Exit 3 with **SKIP3** means restore the named file or select a readable path. Exit 2 with **FAIL2** means correct the option, input layout or invalid record. A failed calculation publishes no partial tables. Invalid options or an occupied destination can fail before diagnostics can be written. Use a new output directory for each attempt. The manifest includes the operation, options and file hashes. The examples assume a locally built CLI JAR and shell variable `JAR` pointing to it. Running these operations needs no Python installation.

## P011 · Read support and shared condition labels

[Billing and colleagues](https://doi.org/10.1038/s41586-026-11048-8) released joint human cell-line calls and the script `make_figures.py` in their [analysis archive](https://doi.org/10.5281/zenodo.21725678). Run from its `data` directory.

```sh
java -jar "$JAR" pandas-tables breakpoints \
  --breakpoints COLO320DM__destruct_breakpoints.tsv \
  --read-cells COLO320DM-destruct-reads-cells.csv.gz \
  --bins 10kb_bin_info.csv --ta-repeats TA_repeats_hg19.bed \
  --out support --no-config --no-log
```

Supply the original tab-separated breakpoint columns and the CSV read-to-cell assignments from the four study libraries. Use one joint call set. The first record for each read comment wins globally, before matching predictions. Both breakends must be on chromosomes 1 through 22, X or Y. A canonical prediction without support raises an error. Check the call table and read export came from the same analysis.

- `support.tsv` gives read counts, distinct cells, call annotations and condition by library and prediction. The span is unavailable across chromosomes. Either endpoint inside an inclusive amplicon interval counts. TA overlap is the sum of clipped, half-open intervals on the same chromosome. Overlapping repeats contribute separately. Missing optional annotations produce `NA` and a warning. To populate them supply the matching `--bins` and `--ta-repeats` files.
- `predictions.tsv` preserves canonical input order. The `samples` field retains all supporting condition names in library order, including shared events. The `label` field uses the authors’ short-name order T0, DMSO, sgFANCM and RP2119. Inspect `n_samples` before applying a condition-specific filter. The operation stops at annotation and assignment. It neither calls new variants nor applies a read threshold.

## P209 · Interpolate a genetic map and count IBD tracts

[Temple and Browning](https://doi.org/10.1016/j.ajhg.2025.09.004) released the [interpolator, crop and focal counting scripts](https://github.com/sdtemple/isweep/tree/bd4af8e1cd0e506116452c1396ddc9d01f56bbad/papers/mult-test-paper). Supply four tab-separated fields without a header in this order — chromosome, marker, cM and bp. Each chromosome needs at least two distinct knots. A linear example spanning 100 cM follows.

```tsv
1	.	0	0
1	.	100	100000000
```

```sh
java -jar "$JAR" pandas-tables interpolate --map knots.tsv --step 0.02 --telocut 2 \
  --out grid --no-config --no-log
java -jar "$JAR" tskibd count-grid --segments segments.ibd --map grid/map.tsv \
  --out counts --no-config --no-log
```

The output `map.tsv` contains chrom, rsid, cm and bp. Chromosomes retain their first-seen order. Within each chromosome the operation sorts by cM, rejects duplicate knots and interpolates fractional bp values. The grid starts one step above the minimum cM with the NumPy floating-point range convention and a stop of maximum minus one step. The default step is 0.02 cM. Without `--telocut` no end trimming occurs. A supplied nonnegative cut uses the global minimum and maximum of the interpolated grid and includes both retained boundaries. For per-chromosome trimming and counting, run each chromosome separately. A **NO_RESULT** grid requires checking the spacing, knot span and cut.

The map command accepts up to two million input lines, 4,096 chromosomes, 16,384 characters per line and ten million generated positions subject to its output size check. Keep inputs in the same assembly and chromosome naming convention. The counting step takes a tab-separated segment table with a header. Its default endpoint fields are Start and End. Select different header names with `--start-column` and `--end-column`. Both ends of each segment are included. The result `counts.tsv` preserves map order and omits uncovered positions. The Java grid uses interpolated doubles directly. The original crop script rereads a text file with pandas, so compare coordinates numerically and inspect near-boundary counts.

## R046 · Sample participation by cell type

The [Pan-GI atlas](https://doi.org/10.1038/s41586-024-07571-1) includes [four variance-analysis notebooks](https://github.com/Teichlab/PanGIAtlas/tree/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/3_healthy_analysis/1_Atlas_breakdown_and_variance_analysis). Supply an H5AD with categorical arrays at `/obs/sampleID`, `/obs/age_unified`, `/obs/level_1_annot` and `/obs/level_2_annot`. Each array must have aligned one-dimensional integer codes and its category labels. Missing values outside the age field require review.

```sh
java -jar "$JAR" pandas-tables atlas --atlas healthy.h5ad \
  --min-cells 10 --min-samples 2 --out participation --no-config --no-log
```

- `sample-counts.tsv` shows the full sample-by-cell-type grid at both annotation levels, including zeros. The two pass flags indicate at least the requested number of cells in that sample and cell type. Ages use the first nonmissing observation in each group. Verify the metadata order if different ages occur for the same sample.
- `summary.tsv` pairs all ages and the authors’ postnatal subset for each cell type. The filter removes `6-13_first_trimester`, `14-20_second_trimester` and `23-31_preterm`. **Missing age stays in the postnatal subset.** The name describes the authors’ filter and does not confirm the ages of those cells.
- The summaries retain groups below the study minimum of 50 total cells or the required number of qualifying samples. Use both insufficiency flags before downstream interpretation. Among samples passing the cell threshold and having a known age in the cell type, the distinct-age count uses the first nonmissing age per sample in the corresponding panel. This is an observation-table calculation. It does not fit the variance model.

## Reproduce the comparisons

Run from the repository root with new output directories. The checks download public, version-pinned files. Use the specified environments only for validation. The native commands above have no dependency on them.

1. For P011 and P209 we used Python 3.9.13, pandas 2.1.4, NumPy 1.26.4 and SciPy 1.13.1. The [breakpoint check](../../../tools/literature/pandas-tables/verify_breakpoints.py) reads the verified author archive, runs the original pandas functions and independently sums TA overlap by chromosome. PyRanges itself was not invoked for that comparison. All 290,634 support rows and 192,013 prediction rows agreed, including 80,267 predictions shared by multiple conditions. The [map check](../../../tools/literature/pandas-tables/verify_map.py) verifies original source hashes before executing the interpolation, end trimming and count code. Across 13 comparisons the maximum absolute differences were below 1.5 × 10⁻⁸ bp and 1.5 × 10⁻¹⁴ cM. Trimmed maps at steps 0.02, 0.05 and 0.10 cM contained 4,798, 1,918 and 959 positions. The boundary checks use synthetic tracts. See the [published count-grid implementation](../../../src/main/java/org/jlinalg/cli/TskibdGridCli.java) for its input checks.
2. For R046 the reporting form lists pandas 1.3.0 and the four notebooks record 1.3.5. We used Python 3.9.13, NumPy 1.21.6 and h5py 3.11.0 with each version separately. [Extract four observation fields](../../../tools/literature/pandas-tables/extract_atlas.py) from the public H5AD using byte ranges and [recorded checksums](../matplotlib/R046-sample-counts.json). This produces a metadata-only fixture for the comparison. The [pandas check](../../../tools/literature/pandas-tables/verify_atlas.py) covers 1,077,238 cells and 367 sample categories. The postnatal subset retained 734,102 cells including 43,799 with missing age. Both versions agreed on all 17,983 sample rows and 98 summaries at 10 cells and 2 samples, then at 15 cells and 3 samples. Nine panels failed at least one threshold at the study defaults. The second setting flagged eleven.

```sh
python tools/literature/pandas-tables/verify_breakpoints.py --java java --jar "$JAR" --out check-breakpoints
python tools/literature/pandas-tables/verify_map.py --java java --jar "$JAR" --out check-map
# In an atlas comparison environment
python tools/literature/pandas-tables/extract_atlas.py --out observations.h5ad
python tools/literature/pandas-tables/verify_atlas.py --java java --jar "$JAR" --atlas observations.h5ad --out check-atlas
```

If the public endpoint no longer provides the recorded version or range requests, use a verified matching H5AD and pass its path to the verifier. The [catalog](../catalog-20261220/README.md) counts these operations once under `review-pandas`.
