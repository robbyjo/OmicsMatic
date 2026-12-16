# TCGA colon adenocarcinoma expression retrieval

[Oliver et al., R046](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) list TCGAbiolinks 2.18.0 for TCGA colon adenocarcinoma bulk RNA expression. Their [BayesPrism notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/5_Bulk_deconvolution/01_BayesPrism_panGI_bulkdeconvolution_rl20.ipynb) loads an already prepared ExpressionSet. The exact historical files, query and preparation remain unknown.

This native Java operation retrieves current open files. It implements the manifest fields from [TCGAbiolinks 2.18.0](https://bioconductor.org/packages/3.12/bioc/src/contrib/TCGAbiolinks_2.18.0.tar.gz) and checks downloads against the [GDC files and data endpoints](https://docs.gdc.cancer.gov/API/Users_Guide/Downloading_Files/). It does not load R, request controlled data, construct an ExpressionSet, normalize counts or run deconvolution.

## Warnings and required actions

- **Check sample types first.** A project can include primary, normal, metastatic and recurrent samples. A file count is not a patient count. Inspect `samples.tsv` before selecting a subset. Confirm that the current STAR workflow fits your study.
- **Exit 3 (SKIP3)** means a file, disk space or public network service is unavailable. Restore the file or connectivity, check available space and retry later. Do not supply a token.
- **Exit 2 (FAIL2)** includes an incomplete response, invalid ID, stale manifest, changed MD5 or malformed metadata. Regenerate the manifest. Check stderr and `WARNINGS.md`. Retry with a new output directory. A failed batch publishes no partial count files.

## Retrieve files

```sh
java -jar omicsmatic-0.4.1.jar tcgabiolinks manifest --out inventory
java -jar omicsmatic-0.4.1.jar tcgabiolinks manifest --response inventory/gdc-files.json --out replay
java -jar omicsmatic-0.4.1.jar tcgabiolinks download --manifest inventory/manifest.tsv --id FILE_UUID --out expression
```

Replace `FILE_UUID` with a selected manifest ID. To retrieve a group, preserve the header and complete rows for the desired IDs in a smaller manifest, then specify `--id all`. **On the original manifest, all requests every file.** Check total bytes and network limits first. The default per-request timeout is 180 seconds. Use `--timeout` to change it.

The live query restricts project, category, type, experimental strategy, workflow and access to TCGA-COAD, Transcriptome Profiling, Gene Expression Quantification, RNA-Seq, STAR - Counts and open. Only released files are accepted. A complete single page is required (up to 5,000 files). The metadata step sorts by file UUID, checks unique file IDs and writes the API response, sample types and a five-column manifest with `id filename md5 size state`. Replay validates a saved response offline. It cannot verify that the saved response is still current.

Before downloading, each selected row must match a fresh open project listing. The command retrieves one file at a time. It checks length and GDC MD5, then reads back the local copy and compares SHA-256. Inspect `downloads.tsv` and `files/<UUID>/<filename>`. The command holds one file at a time in memory. Check `analysis-status.json` and the run manifest for status, hashes and sizes.

## Verification

The [verifier](tcgabiolinks/verify.py) uses Python 3.11 or later, base R and the unmodified Bioconductor source archive linked above. An independent query retrieves the current file records. [The R check](tcgabiolinks/reference.R) evaluates just the original `getManifest` function from the hash-verified archive. The check compares all rows, exercises offline replay and retrieves one open file. It verifies the remote size, MD5, local SHA-256 and the STAR count header. No historical cohort equivalence is implied.

```sh
python -B docs/literature/tcgabiolinks/verify.py --source TCGAbiolinks_2.18.0.tar.gz --java /path/to/java --rscript /path/to/Rscript --jar /path/to/omicsmatic-0.4.1.jar --work new-check --receipt checked.json
```
