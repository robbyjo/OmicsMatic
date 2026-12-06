# Original SAW 7 spatial transcriptomics

The STOmics mouse kidney release C02533C1 supplies the chip mask, paired reads, a microscope image and IPR record, spatial expression matrices, and both unadjusted and adjusted cell matrices. Its released report identifies SAW 7.0.1 and 1,667,882,652 sequenced reads. The mapping control uses the first 200,000 synchronized read pairs from lane V350195543_L01, the complete chip barcode map, and the vendor's complete GRCm38.93 annotation and STAR index. The archived index records genome format 2.7.1a. The original 7.0.1 mapper loaded it successfully. Coordinates and expression measures in the original spatial control come from this chip. [Vendor input and outcome listing](https://en.stomics.tech/col1341/index)

The Git tag and branch both use the name `v7.0`. The tag pins the 7.0.0 pipeline script. A later commit on the branch pins the 7.0.1 script. P117 explicitly reports 7.0.0 and GRCh38. The official Docker registry returns `MANIFEST_UNKNOWN` for `07.0.0` and supplies the separately versioned Linux amd64 07.0.1 image. The original source license accompanies the repository, and the original component terms accompany the vendor's image. [7.0.0 source](https://github.com/STOmics/SAW/tree/4650ea1b173818e2abfd8606c37f8c5edabcca16) · [7.0.1 source](https://github.com/STOmics/SAW/tree/d4a00285c787f9ddd558cf2145a53eb7ed99a38e) · [Runtime identities](ORIGINAL-RUNTIME.json)

## Restore the original programs

On Linux amd64, install a system-supported `umoci` executable and `proot`. Supply paths to both and choose a new private runtime prefix and a separate temporary download cache. The installer verifies the manifest and every compressed layer before unpacking.

```sh
python3 tools/literature/saw/original_image.py \
  --prefix "$HOME/.local/opt/omicsmatic/saw/7.0.1" \
  --cache "$TMPDIR/saw-oci-download" \
  --umoci "$(command -v umoci)" --proot "$(command -v proot)"
```

Set `--runtime-dir` to this prefix when using the original commands. The runtime contains its own Python 3.8 and the original CPU model. Each invocation validates the original scientific executables, pinned model and launcher against the published image record. The deployed copy supports subsequent user analyses. Read, write and process permissions remain those of the caller.

## Scientific interpretation

Gene-expression counts are keyed by gene and spatial coordinates. The original geftools sometimes orders records inside a gene differently across successful runs. Compare the molecule and exon counts together at each coordinate, retaining multiplicities. The released whole-chip BGEF reports geftools 0.8.6. The publicly available 07.0.1 image writes 0.8.14. In runs that read a GEM with no area field, the root HDF5 `gef_area` attribute took different subnormal values across original executions. When bins 1 and 20 were requested, the source logged an internal bin100 calculation for gene statistics. The HDF5 geneExp, wholeExp and wholeExpExon groups contained exactly bins 1 and 20.

The released visualization pyramid supplies tissue and cell masks at bin2. The control expands each original mask pixel into a two-by-two block aligned to the original bin1 expression coordinates. The gene and exon measurements retain the source one-pixel coordinates. The 512-square region starts at chip coordinate (10240, 10240) and contains 63,311 gene-coordinate measurements and 93,450 molecules. The 4,096-square region starts at (8192, 8192) and contains 7,267,370 gene-coordinate measurements, 10,463,331 molecules and 20,536 genes.

The original cell corrector applies a ten-pixel distance and partitions its working mask into blocks. The 512-square mask produced four unadjusted cells and then raised the original Joblib `n_jobs == 0` error. Use a larger field for correction, or request `--adjust false` to retain the original unadjusted GEF. On the 4,096-square field, the unadjusted output contained 542 cell records and 202,325 cell-expression records. The corrected output contained 282 cell records and 310,101 cell-expression records. Cell identifiers and row counts can change under the original correction.

The CellBin original example accepts a registered, single-channel uint8 or uint16 stain TIFF. In an independent 1,024-square region of the published GSM8874477 registered ssDNA image, the direct and packaged 7.0.1 masks agreed at all 1,048,576 pixels, including 63,804 foreground pixels and 454 eight-connected components. The region uses zero-based half-open bounds [11978,13002) × [10827,11851). The study's historical adjusted cell calls have a separate evidence record. [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8874477)


## Sequencing and tissue statistics

The direct vendor pipeline and packaged entry point mapped the same 200,000 read pairs against the complete 624,193,861-barcode chip map. The original CID stage read 200,000 pairs and matched 169,879 barcodes to the chip. After the vendor filters, the STAR summary reports 146,435 input reads and 111,505 uniquely mapped reads (76.15% of its own input). The source produced 138,690 aligned BAM records, 111,505 passing the filter, 100,066 annotated and 96,078 after duplicate removal. The raw expression GEF contained 95,403 gene-coordinate records across 10,982 genes. The comparison checks every decoded BAM record and auxiliary field with multiplicity, the GEF coordinates, molecule and exon counts, the per-DNB table, saturation and the mapping/counting summaries. BAM program paths, timestamps and mapping speed vary across runs.

In the 4,096-square kidney field, the registered stain mask retained 8,634,569 molecules. Expression-based tissue detection retained 8,478,158. Without a matching DNB read-count input the upstream program reports zero reads under tissue even when millions of molecules are present. Supply `--dnb` from the matched lane to calculate read-based statistics. For the sequenced lane all 95,269 occupied expression coordinates match the DNB table after applying the raw GEF offsets of 509 and 719. The matched field contains 12,945 reads and 7,599 molecules; the masked source retained 10,423 reads (80.52%), 6,209 molecules and 2,952 genes. The occupied sparse rectangle ends at local x = 4,094 and y = 4,095, inclusive. The stock program rejected the full 4,096-column mask with `SAW-A50009`. Cropping its last column to the actual GEF extent preserved the registered pixel origin.

## Tissue registration

The single-stain H&E workflow runs upstream `register -w False` and then `imageTools ipr2img -d tissue -r True` on the complete C02533C1 vendor image archive, IPR and expression GEF. The source produced a 26,460 × 26,460 chip-aligned RGB image and tissue mask. The earlier transformed stitch had 24,545 × 22,381 pixels. The packaged workflow selects the final `*_regist.tif` and checks both image and mask dimensions against the IPR registration matrix. The chip coordinates are needed to use the registered mask with the expression data. Across the complete slide, all 2,100,394,800 color-channel measurements, all 700,131,600 mask pixels and all 184 IPR datasets and attributes matched the direct run. The preceding build also completed the same comparison at a short output path. The final build passed with the long output path after moving its private registration workspace to a short Unix socket path. [Direct comparison](ORIGINAL-COMPARISON.json)


## Reproduce the comparisons

The qualification scripts use Python 3.11+, NumPy, SciPy, h5py, Pillow and samtools. The complete registered-image comparator runs in the vendor guest, which supplies tifffile. Restore the objects using each generation-specific restore command. [Reference manifest](ORIGINAL-REFERENCES.json) `original_inputs.py` obtains the deterministic first 200,000 paired reads from the vendor FASTQs. `original_direct.py` runs the pinned vendor script through the end of counting. `original_kidney.py --tile 20 --tiles 1` selects the 512-square block and `--tile 16 --tiles 8` selects the 4,096-square block. Use `original_lane_tissue.py` for the matched sequencing control and `original_registered_crop.py` for the registered human image crop. `original_spatial.py` runs the original image and expression programs directly. `original_qualify.py` runs the packaged operations and compares every scientific output against those direct results. For whole-chip image registration, `original_registration_compare.py` reads both TIFFs at full resolution and checks every IPR attribute and dataset. The recorded test cases carry their own producer hashes.
