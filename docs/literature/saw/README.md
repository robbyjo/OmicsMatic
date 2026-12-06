# Stereo-seq Analysis Workflow

P094 used SAW to map and count reads and segment cells in developing craniofacial tissue. P117 used SAW 7.0.0 to produce tissue and adjusted-cell expression matrices from human adrenal sections. The files deposited by the authors support different checks at different points in those workflows. The paper-specific records in this directory identify the input, resolution and comparison for each check.

## Summarize a cell expression matrix

```sh
java -jar omicsmatic.jar saw cell-summary --h5ad donor.h5ad --out donor-counts
java -jar omicsmatic.jar saw cell-summary --gef sample.adjusted.cellbin.gef --export-matrix true --out adjusted-counts
```

`cells.tsv` contains the stored cell ID and centroid, number of detected genes and summed UMIs. `genes.tsv` contains each gene ID, number of expressing cells and summed UMIs. Both tables preserve the input axis order. The optional `expression.tsv.gz` identifies positive counts by zero-based cell and gene indices so repeated labels and coincident centres remain distinguishable.

For AnnData the default count matrix is `X`. Choose `--matrix layers/counts` or `--matrix raw/X` when the default contains transformed values. The latter uses the accompanying raw gene axis. Supply a matrix known to contain original counts. The command checks that entries are nonnegative whole numbers. It accepts dense, CSR and CSC layouts, combines duplicate sparse entries and ignores stored zeroes. For coordinates it reads `obsm/spatial` or `obsm/X_spatial`, or falls back to the `obs/x` and `obs/y` columns. Use `--spatial-key NAME` to resolve multiple embeddings or `--x-column NAME --y-column NAME` to choose an observation coordinate pair.

For CellBin GEF the command reads `/cellBin/cellExp` in cell-major order. It retains stored cell centroids and records available coordinate offsets and resolution in the manifest. The extra `stored_*` columns retain the producer’s counts for comparison. If they differ from the matrix-derived totals, the output lists the number of affected cells and genes in the manifest and flags the difference in `WARNINGS.md`. This operation summarizes an existing segmentation. To generate cell matrices from a raw expression GEF and registered mask, use `cells-original`.

## Bin spatial expression

```sh
java -jar omicsmatic.jar saw bin-expression --gem sample.gem.gz --bin-size 50 --out bin50
java -jar omicsmatic.jar saw bin-expression --gef sample.raw.gef --bin-size 100 --out bin100
```

The native command uses the gene-expression and whole-expression conventions of the upstream GEF tools. In repeated original 7.0.1 runs, bin1 record order within a gene and the root `gef_area` attribute can vary. Compare count and exon fields by gene and spatial coordinates. The gene-expression output retains gene identity and sparse coordinates. See `saw --help` for supported inputs and outputs.

## Execute original stages

`map-count-original` accepts **one paired-end Q40 lane**. For a vendor-named mask such as `C02533C1.barcodeToPos.h5`, supply the same slide serial with `--chip`. R1 carries the 25-base spatial barcode and 10-base UMI, and R2 carries the cDNA sequence. For a chip sequenced over multiple lanes, use the vendor workflow that passes all lane BAMs into one joint molecule-counting step. Summing independently deduplicated lane GEFs can count a molecule twice. For single-end Q4 data, use the original split-mask branch with its 24-base barcode.

The tested upstream runtime is the official Linux x86-64 `stomics/saw:07.0.1` image. On a Linux host with Python 3.11 or newer, `umoci` and `proot`, restore the pinned image into a new directory. The download is about 9.36 GB compressed. Allow additional space for unpacking and analysis.

```sh
python3 tools/literature/saw/original_image.py --prefix "$HOME/saw-7.0.1" --cache "$HOME/saw-downloads" --umoci "$(command -v umoci)" --proot "$(command -v proot)"
java -jar omicsmatic.jar saw segment-original --image registered-ssdna.tif --threads 4 --runtime-dir "$HOME/saw-7.0.1" --out nuclei
java -jar omicsmatic.jar saw cells-original --input sample.raw.gef --cell-mask nuclei/cell-mask.tif --runtime-dir "$HOME/saw-7.0.1" --out cell-counts
```

| Original operation | Principal outputs |
| --- | --- |
| `map-count-original` | Mapped and annotated BAMs, barcode read counts, CID and mapping summaries, raw expression GEF, count and saturation summaries |
| `count-original` | Annotated BAM, raw expression GEF, count summary and saturation table |
| `bin-original` | `bins.gef` at the resolutions written by the upstream GEF tools |
| `tissue-original` | Tissue expression and binned GEFs, original tissue statistics, and the inferred mask for expression-based inference |
| `register-original` | Tissue-only registration from original microscope tiles, image QC IPR and expression GEF. Produces registered IPR, image and tissue mask |
| `segment-original` | Registered image-space `cell-mask.tif` |
| `cells-original` | Cell and distance-adjusted cell expression GEFs, or just the cell GEF with `--adjust false` |

Run `java -jar omicsmatic.jar saw --help` for stage-specific inputs. For tissue expression, supply `--dnb` with the original barcode read-count file when interpreting read-level QC. Omitting this optional input still permits molecule quantification. The original tool can print zero tissue read fractions in that case, and the CLI flags them as unavailable. For very small masks the original adjustment algorithm may report `n_jobs == 0`. Supply a larger registered region to calculate adjusted cells, or explicitly select `--adjust false` for the original unadjusted cell counts. Choose a registered ssDNA intensity image for CPU segmentation, or supply an existing registered cell mask to count cells. The historical 7.0.0 image used in P117 was unavailable from the official registry. Requesting that version returns a skip. Select 7.0.1 explicitly to run the verified patch release and retain that version in the analysis record.

**A skipped analysis returns exit code 3.** Read the output’s `WARNINGS.md` for the missing input, executable or runtime. Install or restore the indicated prerequisite, then retry with a new output directory. **A failed analysis returns exit code 2.** Check the reported data error or, for an upstream run, `runtime-error.txt` and `runtime.log`. Completed native analyses with source-count discrepancies retain their tables and warnings. The CLI preserves existing output directories.
