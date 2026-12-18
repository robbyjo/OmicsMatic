# BD Rhapsody counts and sample splits

**Use corrected gene counts and the supplied cell assignments.** The Java command computes expression metrics and splits cells by sample tag. It works offline on a BD RSEC count CSV or a gene-expression Matrix Market directory. It skips raw-read alignment, molecule correction, cell calling and doublet detection.

**Experimental predictions differ from the supplied calls for 2,138 of 5,706 cells in the vendor example.** The optional diagnostic cannot change a group, assign a sample or remove a cell. Use the original labels and inspect the disagreements. See the [BD sample determination method](https://bd-rhapsody-bioinfo-docs.genomics.bd.com/steps/steps_sample_tag.html).

## Run on published files

Download the five public inputs from [sources.json](bd-rhapsody/sources.json) into `inputs` using the listed filenames. Run from the project root. Supply a Java 17 or newer executable and adjust the JAR path to your local build. Each output path must be new.

The optional study preparation uses Python 3.11 or later and R with Matrix and data.table. It checks every input digest before loading the published Seurat object, verifies the count metadata and extracts integer counts. It also extracts the vendor's corrected counts, original calls and tag read counts. No Seurat installation is required.

```sh
python docs/literature/bd-rhapsody/verify.py --inputs inputs --prepare-only --out prepared
java -Xmx4g -jar omicsmatic-0.4.1.jar bd-rhapsody summarize --matrix prepared/mex --species human --calls prepared/calls.csv --tag-reads prepared/reads.csv --split --out vendor
java -Xmx4g -jar omicsmatic-0.4.1.jar bd-rhapsody summarize --matrix inputs/GSM7744280_PBMC_WTA-ST_RSEC_MolsPerCell.csv.gz --species human --calls inputs/GSM7744280_PBMC_WTA-ST_Sample_Tag_Calls.csv.gz --split --out legacy
java -Xmx4g -jar omicsmatic-0.4.1.jar bd-rhapsody summarize --matrix prepared/mouse/mex --species mouse --calls prepared/mouse/calls.csv --qc p051-molecules --out mouse
```

For a full comparison, also install NumPy, SciPy, threadpoolctl and h5py. The verifier reads both MATLAB matrices, checks the vendor tables and all sample splits and compares the mouse selection and retained expression values against the original counts. It creates its own temporary working directory. Keep the JSON for the detailed table of disagreements. A successful verification includes the documented discrepancies.

```sh
python docs/literature/bd-rhapsody/verify.py --inputs inputs --jar omicsmatic-0.4.1.jar --out audit.json
```

## Input and output conventions

* Use `--matrix` with a dense RSEC CSV (cells by gene, `Cell_Index` first) or a folder with `matrix.mtx`, `barcodes.tsv` and `features.tsv`. Plain and gzip files are supported. Use integer general coordinate format, genes by cells, one positive count per nonzero position. Supply unique gene IDs, unique symbols and the type `Gene Expression` in the three feature columns.
* Supply `--species human` for the `MT-` prefix or `--species mouse` for `mt-`. Mitochondrial percentage is undefined at zero depth or without annotated mitochondrial genes. Filtering by this percentage requires mitochondrial symbols.
* `--calls` takes a simple unquoted CSV with the header `Cell_Index,Sample_Tag,Sample_Name`. Use one row per cell. Rows are matched by identifier. Human and mouse tags use the suffixes `_hs` and `_mm`. Retain the original `Multiplet` and `Undetermined` labels. No calls file is needed for pooled metrics.
* `metrics.tsv` describes the input before selection. For each group, molecules are sums of corrected counts and detected targets are distinct genes with positive counts. `cells.tsv` records each label, depth, detection count, mitochondrial content and the first applicable decision. Read `summary.tsv` for counts by decision. Zero-depth cells are excluded from the retained set.
* `--split` writes retained matrices under `groups` in input cell order, preserving all genes. Multiplets and undetermined cells share one directory. `--exclude-multiplets` removes only supplied multiplets. Undetermined cells remain eligible. If a filter is active without splitting, the pooled selection goes to `retained`. No directory is written for an empty selection.

## Evidence and limits

| Source | Input | Result |
| --- | --- | --- |
| [BD multiplex demo](https://scomix.bd.com/hc/en-us/articles/360033748652-BD-Rhapsody-Targeted-mRNA-Assay-Demo-Datasets-v1-Bead), targeted v4.0 | 5,706 cells × 376 genes | 3,043,697 molecules. The two donor groups contain 2,240 and 3,242 cells. The third group contains 187 multiplets and 37 undetermined cells. |
| [GSM7744280](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7744280), human WTA v1.9.1 | 2,983 cells × 16,804 genes | 5,740,665 molecules. The supplied assignments include 67 multiplets and 72 undetermined cells. 541 genes have no detected molecules. |
| [P051 mouse deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301172) | 35,236 cells × 25,644 genes | 125,372,162 counts at 44,488,473 positive positions. The count totals, detected genes and mitochondrial percentages agree with the deposited metadata. |

The [BD handbook](https://www.bdbiosciences.com/content/dam/bdb/marketing-documents/BD_Single_Cell_Genomics_Bioinformatics_Handbook.pdf#page=45) describes the cell metrics. In the demo, the vendor omits 15, 2 and 37 all-zero genes in the two donor matrices and combined remainder respectively. After accounting for these zero rows, every expression value agrees. The two human datasets are external controls.

**Study threshold warning.** The [mouse Methods](https://www.nature.com/articles/s41586-025-09807-0) give an upper cutoff of 300 total gene counts and 20% mitochondrial content. The deposited object is the public mouse reference for this check. It cannot establish the workflow used for the entire atlas. The paper reports GRCm38 for BD analysis while the [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9076691) records GRCm39. No build conversion was attempted.

* `--qc p051-molecules` applies the 300 limit to the column sum. Every cell exceeds 300, so this profile gives **NO_RESULT**. The decision audit assigns 165 cells to the mitochondrial threshold first and 35,071 to the count threshold.
* `--qc p051-features` is a separate sensitivity check using detected genes. It retains 10 cells. Neither interpretation establishes the authors' intended filter. Both cutoffs are strict and values exactly at the limit pass.
* With no study thresholds, `--exclude-multiplets` alone removes the 2,388 supplied multiplets and keeps 32,848 cells, including 3,048 undetermined labels. Check the label definitions before any downstream analysis.

**Diagnostic tag model.** Supply `--tag-reads` with the original per-cell tag reads and `--calls` to inspect `tag-model.tsv`, `tag-predictions.tsv` and `tag-comparison.tsv`. A dominant tag must account for more than 75% of reads to define a calibration singlet. The implementation uses ordinary least squares with an intercept to estimate off-tag noise against total reads and bounds the estimate between zero and the total. It allocates noise by each tag's share of off-tag reads. A corrected count must exceed that tag's lowest calibration count. Tags without calibration cannot pass. The fitted model is an interpretation of the published method. Details such as treatment of shallow cells are unresolved. In the demo it agrees on only 3,568 of 5,706 calls. Use supplied labels for analysis.

## Warnings and recovery

* **SKIP3** means a required input or program is unavailable. Restore the indicated file or install the prerequisite where permitted. Otherwise skip that analysis.
* **FAIL2** means the command or verification failed. Check identifiers, species, matrix dimensions, duplicate entries, thresholds and versions. Choose a new output path.
* **NO_RESULT** returns zero with an explicit warning. Inspect `cells.tsv`, `WARNINGS.md` and `analysis-status.json`. Confirm the threshold direction and units before treating the retained set as meaningful.
