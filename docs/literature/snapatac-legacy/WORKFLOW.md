# Legacy SnapATAC for single-cell chromatin accessibility

Use `snapatac` for the original R package. The `snapatac2` command has its own workflows. The examples below use the executable OmicsMatic JAR and Java 21. Each command writes a new output directory, a status and an input/output checksum manifest. Java reads plain or gzipped Matrix Market and TSV inputs. [Original release source](https://github.com/r3fang/SnapATAC/tree/249f163482c6e4032233ae8dc46a911741de781a) · [SnapATAC2 workflows](../snapatac2/WORKFLOW.md)

## Open SNAP data and prepare accessibility bins

```sh
java -jar omicsmatic.jar snapatac extract --snap-file sample.snap --bin-size 5000 --out counts
java -jar omicsmatic.jar snapatac binarize --matrix counts/matrix.mtx --features counts/features.tsv --cells counts/cells.tsv --out binary
```

`extract` uses the original package to load the requested resolution. A SNAP file must contain that bin size. Use `--slot pmat` for stored peaks, `--snap-rds FILE` for a serialized snap object, or `--snap-rdata FILE --object-name NAME` for an R workspace. `--select-cells FILE` takes a one-column table with header `cell` and preserves the requested order. Native commands can start directly from a feature-by-cell matrix.

`features.tsv` contains `feature, chromosome, start, end, strand` as tab-separated fields, and `cells.tsv` contains a unique identifier per row under `cell`. Intervals use 1-based closed coordinates, and strand is `+`, `-` or `*`. Matrix Market coordinate entries may be integer, real or pattern. Repeated coordinates sum. Stored zero entries remain in the binary output, matching the original sparse slot.

Java applies `makeBinary` by taking the R type-7 quantile of the stored counts at probability 1 minus `--outlier-filter` (default 0.001), using one as the minimum cutoff. Values above the cutoff become zero, other positive values become one. The original rejects a matrix whose maximum is already one. For an explicitly binary matrix, use `--already-binary true` to proceed to the optional filters.

The adult mouse-brain tutorial also excludes blacklist intervals and unwanted chromosomes, then retains only positive bin coverages up to the 95th percentile. Use `--blacklist mm10.blacklist.bed.gz --blacklist-coordinates source-closed --exclude-chromosome 'random|chrM' --coverage-quantile 0.95`. The tutorial passed its blacklist coordinates directly to IRanges. For a conventional 0-based, half-open BED file, use `--blacklist-coordinates bed` to shift the start by one. Coverage is log₁₀(1 + the number of positive cells). Optionally, `--min-cell-bins N` retains cells with **more than** N accessible retained bins. The two coverage tables record the decisions and `bin-summary.tsv` gives both cutoffs. Apply any required sample- or assay-level QC before using this command. [Original mouse-brain tutorial](https://github.com/r3fang/SnapATAC/blob/249f163482c6e4032233ae8dc46a911741de781a/examples/10X_brain_5k/README.md)

## Calculate cell similarity and diffusion coordinates

```sh
java -jar omicsmatic.jar snapatac jaccard --matrix binary/matrix.mtx --features binary/features.tsv --cells binary/cells.tsv --reference-cells landmarks.tsv --out similarity
java -jar omicsmatic.jar snapatac diffusion --matrix binary/matrix.mtx --features binary/features.tsv --cells binary/cells.tsv --eigs 20 --seed 10 --neighbors 15 --knn-dims 15 --umap-dims 15 --out embedding
```

Native `jaccard` writes intersection divided by union for each query/reference cell pair. The default includes all cells on both axes. Select either axis with `--query-cells` and `--reference-cells` to limit the quadratic output. `coverage.tsv` gives the positive-bin count and the fraction of the complete feature axis for each selected cell. A pair of empty cells has an undefined Jaccard value, reported as `NaN`.

`diffusion` calls the original `runDiffusionMaps`, including its coverage regression, normalized similarities, outlier cap and eigendecomposition. The output includes the coefficients, eigenvalues, fitted cell IDs and diffusion components. To project a large dataset, supply an explicit `--landmarks` cell table and optionally `--query-chunk` (default 1,000). The model is fitted on these landmarks and the remaining cells are projected with `runDiffusionMapsExtension`. Leave both options out to fit all cells. The seed controls the original R sampling. Coordinate axes can change sign or rotate within a tied eigenspace across solvers.

`--neighbors K` exports the directed graph from `runKNN`. `--knn-dims D` selects the first D components. Original graph edges can include the query cell itself. `--umap-dims D` requests the original `runViz(method="umap")` on the first D components and writes two-dimensional UMAP coordinates. This last operation uses the R package `umap` with its own neighborhood defaults.

## Fit peak–gene associations

```sh
java -jar omicsmatic.jar snapatac links --matrix peaks.mtx --features peaks.tsv --cells cells.tsv --expression expression.tsv --windows windows.tsv --out default-links
java -jar omicsmatic.jar snapatac links-r --matrix peaks.mtx --features peaks.tsv --cells cells.tsv --expression expression.tsv --windows windows.tsv --out original-links
java -jar omicsmatic.jar snapatac links-pairs --matrix peaks.mtx --features peaks.tsv --cells cells.tsv --expression expression.tsv --pairs eligible-pairs.tsv --out uniform-links
```

The first two commands implement the original `predictGenePeakPair` analysis in Java and R respectively. Supply per-cell expression on the scale used in your analysis, alongside genomic windows for the genes. The original fits accessibility as the outcome, using the supplied gene expression as the predictor. It sets the reported P-value to one when the fitted association is negative. The study’s uniform comparison used preselected gene–peak pairs and retained the two-sided Wald P-value for either direction. `links-pairs` implements that fit from an eligible pairs table. [Link inputs and statistical behavior](LINKS.md) · [Study methods and validation](PAPERS.md)

## Runtime and diagnostics

`extract`, `diffusion` and `links-r` require the original **SnapATAC 1.0.0** R environment. Set `SNAPATAC_RSCRIPT` or pass `--rscript /path/to/Rscript`. For optional UMAP, install the R package `umap` in that same environment. The native commands run with Java alone. The original R calls save stdout, stderr and session information. Warnings are included in the result bundle.

To restore the qualified Linux environment on a permitted host, obtain the pinned SnapATAC source tree at commit `249f163482c6e4032233ae8dc46a911741de781a` and verify its archive against RUNTIME.json. With an installed micromamba, run the following from the project root. Supply a new prefix and an output file for the installation check. [Environment lock](conda-linux-64.txt) · [Expected package and function hashes](RUNTIME.json)

```sh
python3 tools/literature/snapatac_legacy/original_runtime.py install --prefix /path/to/new-snapatac-env --source /path/to/verified/SnapATAC --lock docs/literature/snapatac-legacy/conda-linux-64.txt --solver /path/to/micromamba --out runtime-check.json
export SNAPATAC_RSCRIPT=/path/to/new-snapatac-env/bin/Rscript
```

**SKIP3 — missing data or software.** Read `WARNINGS.md`, supply the named input or select an R environment with the indicated package, then choose a new output directory.

**FAIL2 — inconsistent inputs or a failed fit.** Check the feature/cell axis order, range convention, availability of the requested bin size and the input scale. Inspect `R-stderr.log` for the original failure. Empty cells cannot enter the diffusion fit, and an uninformative gene window can prevent the original link model from producing a slope. Correct the reported cause and retry in a new output directory.
