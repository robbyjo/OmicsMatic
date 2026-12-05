# Original SnapATAC2 QC and doublet controls

Two historical Linux releases were exercised against the same observed human PBMC fragments. The EasySci paper reports **1.99.99.3** explicitly. The adult mouse atlas authors state that their analysis and H5ADs used SnapATAC2 versions **at or before 2.4.0**. The project qualifies 2.4.0 as a compatible released implementation. Their paper-era recipe cloned upstream without specifying a revision. [EasySci methods](https://doi.org/10.1038/s41588-023-01572-y) · [Mouse atlas methods](https://doi.org/10.1038/s41586-023-06824-9) · [Paper-era version statement](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/README.org)

## What the comparison measures

The fragment input comes from 10x Genomics’ human PBMC 500 example. The restored archive matches the SHA-256 in the original 2.4.0 dataset registry. The control selects the 180 barcodes with greatest coverage in the first 30 Mb of GRCh38 chromosome 1, breaking ties by barcode. All 118,807 distinct fragment rows for those barcodes in the interval retain their original coordinates and read support. GENCODE v41 basic GFF3 supplies the transcript coordinates. The benchmark uses the corresponding chromosome size and ENCODE hg38 blacklist v2. The thresholds 500 fragments and TSS enrichment 5 exercise this regional control. Each paper's published thresholds are also checked independently. [SnapATAC2 original example documentation](https://snapatac2.scverse.org/version/2.4/reference/datasets.html) · [PBMC fragment archive](https://doi.org/10.5281/zenodo.11352657) · [Four recoverable reference objects](ORIGINAL-REFERENCES.json)

The independent runner calls each installed release directly on the original five-column fragment rows. It compares all cell barcodes, unique fragment counts, TSS enrichment, duplicate and mitochondrial fractions, and threshold decisions. It reads the retained insertion matrices in full. SnapATAC2 1.99.99.3 may emit cells in different orders on successive imports of a file unsorted by barcode. The technical comparator matches rows by barcode. The ordinary QC report sorts by barcode, and its filtered H5AD preserves the corresponding input object's order. The 1.99.99.3 format uses `obsm/base_count`; 2.4.0 uses `obsm/insertion`. [Release identities](ORIGINAL-RUNTIMES.json)

The 2.4.0 benchmark uses the mouse atlas's analysis of a 500-bp tile matrix, including both 0.005 quantile filters, the supplied blacklist, one selection iteration, an expected doublet rate of 0.08, and seed 0. It checks every sparse matrix entry, selected tile, raw doublet score, inferred probability and threshold decision. The authors’ final script keeps cells whose **doublet probability is ≤0.5**. The article describes a **doublet score >0.5** criterion. The CLI defaults to the final script's probability criterion and records the selected quantity and strict calling operator. A separate raw-score cutoff of 0.1 exercises positive calls on the regional PBMC control. [Tile and Scrublet source](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/01.clustering/script/sa2.qc.dlt.py) · [Final doublet filter](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/8d090924b7a75ef6bf12f6a6ee396092d9437559/01.clustering/script/sa2.rm.dlt.py)

## Reproduce the checks

The final build reproduced all 5,760 QC values across the eight edition-and-threshold comparisons. Both editions retained 177 of 180 cells at the regional 500-fragment and 5-enrichment cutoffs. The 2.4.0 tile matrix contained 113,577 nonzero entries in 497,913 columns, of which 23,242 passed feature selection. Both complete score vectors agreed exactly with direct original calls. The probability cutoff retained 177 singlets, and the alternate raw-score cutoff retained 164; each ID list matched in original order. [All ten numerical checks](ORIGINAL-PACKAGED.json) · [Missing-input, runtime and empty-result outcomes](ORIGINAL-RECOVERY.json)

`doublets.tsv` contains every barcode and both original threshold quantities. `singlets.tsv` contains barcodes with finite values at or below the selected threshold, in the input H5AD's order. Values above the threshold give doublet calls. A nonfinite value leaves the barcode unassigned to either class. Supply `singlets.tsv` directly as `--barcodes` for downstream clustering or gene activity.

Both releases accepted GTF and GFF3 transcript records in fragment QC. We held 1,975 transcript intervals and their strands fixed, using only `ID` attributes for the GFF3 and `gene_id` plus `transcript_id` for the GTF. All 180 barcodes had positive, exactly matching TSS enrichment scores in each release. If TSS estimates are zero, check for transcript features, the assembly and matching chromosome labels. [Annotation comparison](ORIGINAL-ANNOTATION.json) · [Original 1.99.99.3 import](https://github.com/scverse/SnapATAC2/blob/d58c7b637ed9e7b2f6e2c9b193ca1e6db960a72a/snapatac2-python/src/lib.rs)

Install each original release with a new user-owned prefix, an existing Linux x86_64 CPython 3.10 interpreter and a writable download directory. Both wheels carry the MIT license. The installer verifies each wheel before installation and records the compiled extension and preprocessing source hashes before publishing the launcher. [Release 1.99.99.3](https://pypi.org/project/snapatac2/1.99.99.3/) · [Release 2.4.0](https://pypi.org/project/snapatac2/2.4.0/)

```sh
src=tools/literature/snapatac2
runtime="$HOME/.local/opt/omicsmatic/snapatac2"
bash "$src/install_cpu.sh" 1.99.99.3 "$runtime/1.99.99.3" "$PY310" "$downloads"
bash "$src/install_cpu.sh" 2.4.0 "$runtime/2.4.0" "$PY310" "$downloads"
```

Use the four generation-specific restoration commands in the reference manifest, executing them in `$work/refs`. Use Python 3.11 or newer for the control preparation script. Supply an unused output path for each command.

```sh
python3 "$src/prepare_original_control.py" "$work/refs" "$work/control"
for version in 1.99.99.3 2.4.0; do
  "$runtime/$version/bin/python" "$src/original_control.py" "$version" \
    "$work/control" "$work/direct-$version"
done
cp src/main/resources/org/jlinalg/omics/snapatac2/workflow.py "$work/workflow.py"
"$runtime/2.4.0/bin/python" "$src/compare_original.py" \
  --work "$work" --runtime "$runtime" --output "$work/packaged" \
  --jar "$jar" --jar-sha256 "$jar_sha256" --receipt "$work/ORIGINAL-PACKAGED.json"
```

Confirm the JAR and workflow source come from the same published build. A run with zero passing cells retains the QC table and empty H5AD, marks the result unreportable, and exits 2. Inspect the annotation, chromosome names, assembly and thresholds before attempting downstream analysis. Original runtime installation failures report the affected dependency and action. A complete study-level doublet recall comparison requires the original cells before filtering. The mouse atlas’s deposited per-sample H5ADs already exclude called doublets. [Mouse atlas GEO files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246791)
