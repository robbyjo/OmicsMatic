# AnnData qualification on public human data

## Eight original periodontitis samples

The Pan-GI atlas authors combined eight public count matrices from GSE164241 before analyzing fibroblasts. The public OmicsMatic JAR used `anndata concat-original` with AnnData 0.10.7 and the default modern inner join. The comparator called `anndata.concat(batches, axis=0)` directly on the original measurements, following the authors’ notebook. The notebook reports a 45,712-cell by 33,694-gene result and leaves the AnnData release unspecified. [Pinned author notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/2_Oral_mucosa_fibroblast_analysis/03_Periodontitis_analysis/03a_Process_periodontitis_data_Williams2021.ipynb#L88) · [Original GEO counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164241)

| Quantity | Observed |
| --- | ---: |
| Cells | 45,712 |
| Shared features | 33,694 |
| Stored matrix entries | 51,414,147 |
| Sum of counts | 193,477,600 |

The comparator checked the cell order, gene order, observation and feature tables, empty annotation slots, and all three arrays of the sparse integer matrix. Both public and cumulative packages matched every index and count. The script prefixes the original barcodes with the authors’ sample identifiers. For H5AD storage, it writes the integer field labels from the headerless GEO tables as strings. The direct comparison retains the original labels until the serialization comparison. This replay ends at the combined count matrix, before downstream annotation and mapping.

### Repeat the comparison

Use Python with AnnData 0.10.7, pandas, NumPy, SciPy and threadpoolctl, plus Java and the built OmicsMatic JAR. The source manifest lists the original URL, byte length and SHA-256 of each input. Run these commands from the repository root in a POSIX shell, setting `jar` to the JAR path. Expect to use several GB of memory and disk for the full comparison. [Input manifest](R046-INPUTS.tsv) · [Full-matrix comparator](../../../tools/literature/anndata_r046.py)

```sh
jar=/path/to/omicsmatic.jar
mkdir -p geo-inputs
tail -n +2 docs/literature/anndata/R046-INPUTS.tsv |
  while IFS="$(printf '\t')" read -r filename bytes sha256 url; do
    curl --fail --location --retry 2 --output "geo-inputs/$filename" "$url" || exit 1
  done
python tools/literature/anndata_r046.py --data-dir geo-inputs --work-dir r046-check --jar "$jar"
```

The verifier checks the 24 original file hashes and compares the CLI result against the in-memory upstream result. It writes the per-sample sizes, matrix checksums and tested JAR hash to `r046-check/comparison.json`. Choose a new work directory for each run.

## Other public data controls

| Input | Packaged comparison |
| --- | --- |
| PBMC3k | AnnData 0.8.0, 0.9.2 and 0.10.7 each passed 16 comparisons of creation, joins, subsetting, transposition, alignment and H5AD storage on measured data. Compressed storage layout can differ across write modes. All decoded comparisons passed. [Public PBMC data](https://doi.org/10.6084/m9.figshare.22577536.v2) |
| Lung tumor imaging | With AnnData 0.9.2, creation of a 225,319-cell matrix, round-trip of 210,945 cells and a legacy join of 14,668 cells each matched its retained direct-library H5AD byte-for-byte. [Public tissue imaging](https://doi.org/10.5281/zenodo.10258578) |
| Neural organoid atlas | The 128-cell, 32,732-gene join and two 3,000-gene reference alignments under 0.9.2 each matched its retained direct-library H5AD byte-for-byte. One alignment used raw counts and the other processed expression. [Public organoid data](https://doi.org/10.5281/zenodo.14161275) |
| Human cortex | Three AnnData 0.10.7 comparisons verified filtering, blockwise selection and transposition. In a public section, the cortical study’s gene predicate retained 18,898 of 33,538 features and 13,180,554 counts across 3,639 spots. This used an independent public tissue section. [Public cortical matrix](https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/151673_filtered_feature_bc_matrix.h5) |

**Warnings and recovery.** Across the three AnnData releases, all 18 skip or failure cases returned the expected exit code and diagnostics. For `SKIP3`, supply a readable input and an interpreter with the requested AnnData release. For `FAIL2`, check H5AD readability and the reported cell or gene identifiers. Read `WARNINGS.md` and retry in a new output directory. [Command and installation guide](README.md) · [Methods and scope in all 16 papers](PUBLIC-STUDY-USES.md)
