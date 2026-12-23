# Sample PCA on transformed expression or chromatin measurements

Use `deseq2-normalize pca` to check which samples vary together. The Java command selects variable features and draws an SVG with the same data units on both axes. It also saves sample scores, variance fractions and the selected features. No R installation is needed for PCA.

**Use transformed data.** Supply a complete [VST](deseq2-vst.md), [rlog](deseq2-rlog.md) or [batch-adjusted](limma-batch.md) matrix. Raw counts can pass numeric validation. Confirm the scale, library normalization and sample order yourself. Keep the original counts for differential testing.

## Try the example

Run these commands from the repository root. Replace the jar path with your installed package and choose fresh output folders. The [example matrix](../../examples/limma-workflows/BATCH/matrix.tsv) has 12 samples. The first command colors the samples by batch. The second removes batch terms with the supplied design. The third repeats PCA on adjusted values.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar deseq2-normalize pca --matrix examples/limma-workflows/BATCH/matrix.tsv --metadata examples/limma-workflows/BATCH/batch.tsv --intgroup batch --out before --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar limma-tools remove-batch --matrix examples/limma-workflows/BATCH/matrix.tsv --design examples/limma-workflows/BATCH/design.tsv --batch examples/limma-workflows/BATCH/batch.tsv --out adjusted
java -jar build/cli/omicsmatic-0.4.1.jar deseq2-normalize pca --matrix adjusted/adjusted.tsv --metadata examples/limma-workflows/BATCH/batch.tsv --intgroup batch --out after --no-config --no-log
```

Open `before/pca.svg` and `after/pca.svg`. Each plot has its own feature ranking, fitted axes and limits. Compare sample neighborhoods and read the axis percentages. Do not treat apparent movement between the two plots as a paired change on fixed axes.

## Supply your own data

Use unquoted, tab-separated UTF-8 tables. Gzip files ending in `.gz` are supported.

| Option | Contract |
| --- | --- |
| `--matrix` | First header `gene`, `feature` or `feature_id`, then unique sample IDs. One row per unique feature ID. Negative values are valid. Supply finite decimal numbers in every cell. |
| `--metadata` | First header `sample` or `sample_id`, then 1–256 uniquely named columns. Include one row per sample in exact matrix order. Identifiers stay literal, including `001` and `NA`. |
| `--intgroup` | Defaults to `condition`. Supply one column or a comma-separated list such as `cell,state`. Each selected value must be nonblank. Labels are categorical strings. Multiple labels are joined with a colon in the requested order. |
| `--ntop` | Defaults to 500. Use an integer of at least 2. Selection stops at the available number of features. |
| `--pcs` | Two distinct one-based components in x,y order. Defaults to `1,2`. For example, `4,2` needs at least four samples and four selected features. |
| `--out` | New output folder. Do not reuse a previous attempt. |

Color fields never change the fit. A covariate that must be removed or retained needs a separate model before PCA. When passing a VST export into the limma command, change only its first header from `gene` to `feature_id`. PCA accepts both.

## Read the output

* `scores.tsv` contains the two requested PCs, the group and the sample name, then the original metadata with a `meta.` prefix to avoid name collisions. Each point in `pca.svg` has a sample and group tooltip. Points at the same position overlap.
* `variance.tsv` reports the variance and fraction for each plotted component. Fractions use the total variance of **all** components on the selected features. They need not add up to one.
* `loadings.tsv` lists features in selection order, with one-based source row, sample variance, mean and loadings. The calculation ranks rows by decreasing sample variance with ties resolved in input order. It centers each selected feature across samples without scaling to unit variance. SVD scores are the left singular vectors multiplied by singular values. Signs follow the largest absolute loading. Signs can differ across software without changing distances.
* `analysis-status.json`, the manifest and `WARNINGS.md` record completion, settings, input hashes and interpretation limits. Check the warning file even on exit 0.

**SKIP3** means a required file was absent. Restore that file. **FAIL2** means an input, option, output path or capacity check failed. Correct it and use a new output path. Existing outputs are preserved. The command never fills missing expression or reorders samples.

**Do not interpret undefined axes.** Flat matrices give zero scores and `NaN` fractions. For tied singular values, compare the entire tied subspace. A single direction can rotate between backends. If group labels collide after joining, inspect the separate metadata columns.

The dense calculation accepts up to 2 million features, 8,192 samples and 20 million cells. The selected matrix is limited to 2 million cells and 500 million for cells multiplied by its smaller dimension. Allow sufficient Java heap. The reader limits lines to 2 million characters, matrix rows together to 512 million characters and metadata rows together to 16 million. A smaller feature set changes the analysis.

## Evidence and scope

[Arce et al., Nature](https://doi.org/10.1038/s41586-024-08314-y) is P032 in the [catalog](catalog-20261223/README.md). In [script 09](https://zenodo.org/records/13924126/files/Statistical_analyses.zip) the authors transform chromatin peak counts and adjust for donor or batch. They color the first PCA by KO and Donor and the second by KO and Stim. The exact peak-count CSVs were unavailable. The PCA calls omit an explicit version. The article's differential testing version cannot establish which implementation drew these plots.

The [validation results](deseq2-pca/RESULTS.json) cover an independent control using all 61,852 genes and 96 libraries from [GSE276096](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276096). We kept source order and derived descriptive fields from library IDs. We applied DESeq2's default blind VST across all libraries and used its fitted trend in Java. The adjusted control removes the donor term with an intercept only. It does not establish a suitable adjustment for biological inference. The study's chromatin figures remain unreproduced.

[The verifier](../../tools/literature/deseq2_pca/verify.py) compares the Java results to [DESeq2 plotPCA](https://github.com/thelovelab/DESeq2/blob/devel/R/plots.R), rotation and variance from R prcomp, and an independent NumPy eigendecomposition of the sample Gram matrix. The exact versions used are R 4.6.1, DESeq2 1.52.0, matrixStats 1.6.0, limma 3.68.5, Python 3.11.9 and NumPy 1.26.4. It checks the two source archives by SHA-256, selected row identities, groups, sample order, sign-aligned scores and loadings, fractions, SVG coordinates, flat input and failure handling.

For a fresh comparison, download the [original counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE276nnn/GSE276096/suppl/GSE276096_dedup_counts_all.csv.gz) and script ZIP linked above. Use new directories with both runtimes on the path. Run with assertions enabled.

```sh
python -B tools/literature/deseq2_pca/verify.py --counts GSE276096_dedup_counts_all.csv.gz --scripts Statistical_analyses.zip --controls controls --jar build/cli/omicsmatic-0.4.1.jar --out checks
```

Omit `--counts` and `--scripts` to reuse your own verified controls from that run. If dependencies cannot be installed, skip this reference comparison. The Java PCA command works on an existing transformed matrix.
