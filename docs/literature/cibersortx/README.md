# Cell fractions from bulk expression

OmicsMatic can estimate relative cell-type fractions from an existing signature, prepare a single-cell reference for signature training, and analyze a table of previously estimated fractions. All three commands run locally in Java. Use a new output directory for each run. [Build and executable verification](BUILD.json)

**Stanford runtime license.** Each user running `signature-original` or `fractions-original` must supply their own CIBERSORTx license, local Fractions image, and personal Stanford credentials. Set `CIBERSORTX_EMAIL` and `CIBERSORTX_TOKEN` through your private environment or credential manager. The native Java commands below run locally without these credentials. [Original runtime setup](ORIGINAL.md) · [Stanford access](https://cibersortx.stanford.edu/)

## Estimate relative fractions

```shell
java -jar omicsmatic.jar cibersortx fractions \
    --signature signature.tsv --mixture bulk.tsv \
    --mode none --permutations 0 --quantile-normalization false --out fit
```

Both inputs are tab-delimited gene-by-profile matrices on a nonnegative linear expression scale. The signature has a gene identifier column followed by one column per cell type. The mixture has a gene identifier column followed by one column per sample. Supply unique, matching identifiers in both. The solver uses their exact gene intersection and reports the counts used. A logged matrix must first be returned to its documented linear expression scale; the command does not infer or undo a transformation. With `--quantile-normalization true`, the full mixture matrix is quantile-normalized before selecting the shared genes.

The solver standardizes the shared signature across all gene-by-cell-type entries with one mean and sample standard deviation. It standardizes each mixture sample separately across its shared genes. Each sample is fitted at ν = 0.25, 0.5 and 0.75 using linear LIBSVM. Negative cell-type weights are set to zero, the remaining weights are normalized to sum to one, and the fit with the smallest reconstruction RMSE is retained. `fractions.tsv` contains the fractions, correlation and RMSE. `fits.tsv` records the selected ν and number of nonzero components. The native estimator supports relative fractions without batch correction and with zero permutations. These weights describe the fitted mixture of supplied expression signatures. The output P-value field contains the original untested sentinel, 9999. Filtering this output by a P-value threshold will exclude every sample. [Inference implementation](../../../src/main/java/org/jlinalg/singlecell/RelativeFractionSvr.java) · [Original ν-SVR procedure](https://pmc.ncbi.nlm.nih.gov/articles/PMC4739640/) · [CIBERSORTx methodology](https://doi.org/10.1038/s41587-019-0114-2) · [LIBSVM](https://www.csie.ntu.edu.tw/~cjlin/libsvm/)

## Prepare a cell-labelled reference

```shell
java -jar omicsmatic.jar cibersortx prepare-reference \
    --expression expression.tsv.gz --labels cell-labels.tsv \
    --cell-column cell --label-column phenotype --out reference
```

The expression matrix contains genes in rows and individual cells in columns. The metadata maps cell IDs to phenotypes. The command writes each retained cell's expression to `reference.tsv` and uses its phenotype as its column header. Repeated headers preserve individual cell observations. To select or group source annotations, add `--classes classes.tsv` with `source` and `phenotype` columns. `cells.tsv` and `phenotypes.tsv` expose the selected cells and class sizes. A trained gene-by-cell-type signature is a separate input to `fractions`. [Reference preparation and accepted identifier formats](NATIVE.md)

## Summarize reported cell fractions

```shell
java -jar omicsmatic.jar cibersortx summarize-fractions \
    --fractions reported-fractions.tsv --groups groups.tsv \
    --p-below 0.05 --out summary
```

Start with one row per mixture and one abundance column per cell type. Supply `--p-below` only when the result includes original fit P-values. Admission is strictly below the cutoff. Missing P-values and 9999 cannot pass. Omit the option to retain those samples. For absolute scores use `--mode absolute`. `groups.tsv` maps `mixture` to `group`; it is optional. Outputs include the retained `fractions.tsv`, per-mixture decisions, and per-group mean, sample standard deviation, median and range. Optional `--contrasts` and `--omnibus true` add specified Wilcoxon and Kruskal–Wallis tests. See the test direction and multiple-testing conventions before interpreting reported probabilities. [Postprocessing guide](NATIVE.md)

## What was verified

The released eight-sample human PBMC benchmark provides a paired signature, bulk mixture and original CIBERSORTx output for checking native no-batch inference. Independent postprocessing checks preserved all 3,000 abundances in the Stanford authors' 250-sample lung example and all 24 abundances and 24 fit fields in the PBMC table. Other controls used 376 human cortical cells and independently analyzed grouped whole-blood samples. [Original result checks](ORIGINAL-COMPARISON.json) · [Reference preparation and group-test checks](NATIVE-COMPARISON.json) · [Public inference reference recovery](INFERENCE-REFERENCES.json)

Both catalogued studies used Stanford's B-mode procedure. P046 reports 100 permutations and an eight-class human cortex reference. P148 used LM22, disabled quantile normalization and applied a P < 0.05 filter. Their public data support independent checks of the reference alternatives and printed fractions in P046, and of the immune-abundance figures and reported rank-test results in P148. The papers do not report executable versions. [Paper findings, data availability and discrepancies](PAPERS.md)

**Licensed original execution was skipped at the user's request.** The family also includes `signature-original` and `fractions-original` for users with an existing authorized installation. Missing runtime or licensed credentials produce exit 3 and recovery instructions in `WARNINGS.md`. Invalid inputs produce exit 2. The scientific checks above cover public data and the indicated native operations. A fresh licensed B-mode replay remains unverified. [Original runtime prerequisites and commands](ORIGINAL.md) · [Stanford licensing and access](https://cibersortx.stanford.edu/)
