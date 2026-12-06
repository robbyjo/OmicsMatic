# Original SnapATAC controls

The comparisons use the original R SnapATAC 1.0.0 functions at commit `249f163482c6e4032233ae8dc46a911741de781a`. The controls exercise legacy SNAP files, 5 kb mouse cortex accessibility and paired human blood-cell expression and accessibility. Software parity and reproduction of the original tutorial cohort are separate measurements. [Original source](https://github.com/r3fang/SnapATAC/tree/249f163482c6e4032233ae8dc46a911741de781a)

## Inputs

- **Mouse packaged example.** The release includes a SNAP HDF5 file and a saved R object drawn from the mouse secondary motor cortex. Each has 171 barcodes, 27,348 100 kb bins and 1,000 peaks. Compare the original saved matrices independently for each container. Creating an RDS from the published object also exercises the single-object RDS route.
- **Mouse 5 kb tutorial.** The original script's log10 fragment-depth and promoter-fraction criteria select 4,100 barcodes from the complete 10x Cell Ranger ATAC 1.1.0 QC table. The bounded comparison uses the first 256 selected source rows and all their records from the complete fragment file. The public SnapTools 1.4.8 `snap_pre` and `snap_bmat` routines produce the SNAP file with the UCSC mm10 chromosome sizes and 5 kb bins. A 10x fragment row represents one distinct fragment independent of its PCR read-support field. The original bin counter increments each distinct endpoint bin once per fragment. [Mouse source](https://www.10xgenomics.com/datasets/fresh-cortex-from-adult-mouse-brain-p-50-1-standard-1-1-0) [Brain tutorial](https://github.com/r3fang/SnapATAC/tree/249f163482c6e4032233ae8dc46a911741de781a/examples/10X_brain_5k)
- **Paired human PBMC.** The Cell Ranger ARC 2.0.0 public filtered matrix contains 2,711 matched RNA and ATAC barcodes, 36,601 gene features and 98,319 peaks. The comparison includes every barcode and all 141 released peaks overlapping the 500,001-base windows around the midpoints of the released ACTB and GAPDH gene intervals. It uses measured RNA UMI counts and binary ATAC detection per cell. The historical PBMC tutorial used imputed expression and an earlier reference. These numbers describe a paired-assay software comparison. [Paired 10x source](https://www.10xgenomics.com/datasets/pbmc-from-a-healthy-donor-granulocytes-removed-through-cell-sorting-3-k-1-standard-2-0-0)

The 256 cortex barcodes contribute 5,917,108 original fragment rows. SnapTools retains 5,903,276 with a maximum fragment length of 1,000 bases and returns 546,206 bins. Removing 103 blacklist-overlapping bins leaves 546,103, and the chromosome exclusion leaves 545,183. Both counts match the tutorial. The depth filter on this particular cohort retains 407,210 bins, with 3,139,930 positive entries and 446 stored zeroes. Full and 128-landmark diffusion controls each produce eight components, 2,560 directed neighbor entries and 256 two-dimensional UMAP coordinates.

The published demo SNAP and RData have 29,132 and 29,115 stored bin counts, respectively. The comparison independently checks each container against its own original R extraction.

The historical brain SNAP download and PBMC tutorial's complete imputed query were unavailable at the tutorial locations during validation. The brain example uses a publicly recoverable v1 mouse blacklist. The original tutorial's reported final bin count for 4,100 cells is cohort-dependent.

## Restore and run

Use a new working directory with subdirectories `refs`, `source`, `snaptools-source`, `interchange` and `results`. Restore each original from its exact GCS generation in `REFERENCES.json`, or use `original_references.py --refs refs --out restored.json` with the project reference helpers available on the Python path. Unpack the verified SnapATAC and SnapTools archives into the respective source directories with a single top-level prefix removed. The preparation utility needs Python with NumPy 1.x, SciPy, pandas, h5py, pysam and pybedtools. NumPy 1.x supports the original SnapTools byte-string API.

```bash
python3 original_runtime.py install --solver /path/to/micromamba --prefix /new/snapatac \
  --source source --lock conda-linux-64.txt --out runtime.json
python3 original_prepare.py paired --refs refs --out interchange/paired
python3 original_prepare.py cortex --refs refs --out interchange/cortex --snaptools snaptools-source
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for mode in demo paired cortex; do
  /new/snapatac/bin/Rscript --vanilla original_run.R . "$mode" "results/direct-$mode"
  python3 original_compare.py "$mode" --workspace . --jar /path/to/omicsmatic.jar \
    --rscript /new/snapatac/bin/Rscript --out "results/packaged-$mode"
done
```

The direct script attaches GenomicRanges and Matrix as in the tutorials. The upstream gene–peak function calls genomic-range accessors by their unqualified names, so a fresh R session must make these accessors available. The headless R environment can emit a Tk display warning during package startup. Numerical comparisons check the actual output tables and matrices.

## Numerical checks

The cortex comparison checks all sparse coordinates, explicit stored zeroes, ordered cell and genomic-feature labels, all pairwise Jaccard indices, and the two coverage vectors. It runs the original trained diffusion maps for all cells and with alternate cells as landmarks, projects the remainder in chunks, then compares eigenvalues, coefficients, eigenvector coordinates, nearest-neighbor graph edges and weights, and the UMAP embedding under fixed seeds. The paired control compares beta, standard error, Wald z statistic, p-value and negative log p-value for every original feature and gene. Sign alignment accommodates the arbitrary direction of an eigenvector. The comparator fails if any tested value exceeds its recorded tolerance.
