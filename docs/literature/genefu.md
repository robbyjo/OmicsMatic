# PAM50 with genefu in Java

**Research use only.** Use a prepared expression cohort. Open `WARNINGS.md`
when present and use `subtype` only for rows marked `OK`. In particular, an
all-missing correlation vector can give a raw Basal call. A `NO_RESULT`
row has no usable assignment. Never use the raw label as a fallback.

## Run

```sh
java -jar omicsmatic.jar genefu --expression expression.tsv --model genefu_2.46.0.tar.gz --out pam50
java -jar omicsmatic.jar genefu --expression probes.tsv --mapping ids.tsv --model download:2.46.0 --out mapped
```

The Java command reads the original model directly from a verified
[Bioconductor genefu](https://bioconductor.org/packages/release/bioc/html/genefu.html)
source archive. It neither installs R nor runs package code. For offline use,
supply a file from the table. Alternatively, request `download:2.42.0` or
`download:2.46.0` to fetch the corresponding archive into memory for this
invocation. No expression data are sent. Only these SHA-256 values are accepted.

| Source archive | SHA-256 |
| --- | --- |
| [2.42.0, Bioconductor 3.22](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.22/bioc/src/contrib/genefu_2.42.0.tar.gz) | `3f0826aa618e20eaa1364b8ac430c25541013bb2241e2fb05d9387eb38244684` |
| [2.46.0, Bioconductor 3.24](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.24/bioc/src/contrib/genefu_2.46.0.tar.gz) | `888aac7afe8f2fadab068409e86f2b47424ad4783ba378d36b68c1e4cde9677a` |

**Exit 3 means skipped.** Restore the indicated file or supply a verified
local archive if the download is unavailable. Leave the run skipped if
access is prohibited. **Exit 2 means failure.** Check the archive checksum,
unique names, measurement format and shared identifiers. Retry with a new
output path. No prediction tables are published on either failure. An exit
of zero can still include individual or cohort-wide `NO_RESULT` rows.

## Prepare the input

- Use a tab-separated matrix with `feature` in the first column and at least
  two unique sample IDs across the remaining columns. Supply one unique
  probe per row and finite measurements or literal `NA`. Resolve duplicate
  row names before running. Preserve your preprocessing decisions.
- Without `--mapping`, probe names must match the model exactly. For Entrez
  mapping, provide a TSV with `probe` and `EntrezGene.ID`, one row per input
  probe, using positive integer IDs or `NA`. For a gene with several probes,
  genefu first drops all-missing rows, then selects the largest sample
  standard deviation multiplied by `1 + log((samples + 1)/(missing + 1))`.
  Undefined scores sort last. Equal scores retain input order.
- Verify that the cohort and upstream expression normalization are
  appropriate. The model rescales each gene across the submitted samples.
  Changing the cohort can change a sample's classification.

## Interpret the files

`mapping.tsv` lists the selected probe, model probe and model Entrez ID in
model order. A partial panel is flagged. Check this file before interpreting
results, especially when only a few genes overlap.

`profiles.tsv` records robust scaling. The Java implementation uses the
centroid ranks and annotations from the archive's `pam50_model.csv` and
the scaling rule of [molecular.subtyping with pam50.robust](https://github.com/bioc/genefu/blob/451eea8c030d767d7599e2d497d28c15e275f87b/R/molecular.subtyping.R#L185-L188).
It maps the 2.5th and 97.5th percentiles (R type 7) to −1 and +1, without
clipping. Missing values are omitted when estimating the percentiles.
A zero range can produce signed infinities, which enter the ranks.
The TSV uses `NA` for both missing values and undefined arithmetic.
Above 90% missing measurements in the selected matrix, the whole cohort
returns missing profiles and assignments.

`predictions.tsv` includes the usable gene count, five Spearman correlations
on complete pairs, the normalized positive parts of those correlations and
the corresponding one-hot indicators. Equal ranks are averaged. The first
maximum in Basal, Her2, LumA, LumB, Normal order wins. The weights have no
clinical probability calibration. Fewer than four usable genes, constant
sample ranks or no positive correlation prevent a usable call. Preserve
`raw_subtype` only for software comparisons. Keep all sample outputs private.

## Evidence and limits

[P042, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/#Sec19)
reports PAM50 subtyping with genefu after duplicate and missing-value removal.
The paper does not specify the package release, exact mapping or full
preprocessing. To reproduce the study, obtain the authorized expression
matrix and cohort definition, then recover those choices. The separate
[iC10 workbook audit](ic10.md) checks the released labels. Neither comparison
reconstructs the patient-level fits.

The [aggregate checks](genefu/RESULTS.json) cover the original R functions in
both releases, including their robust model and the bundled [VDXS example](https://github.com/bioc/genefu/blob/451eea8c030d767d7599e2d497d28c15e275f87b/man/vdxs.Rd).
All 150 example assignments agree on the 32 selected probes. Eleven further
synthetic cases check shuffled and duplicate probes, ties, missing values,
zero ranges and nonpositive correlations. No package models or sample
measurements are bundled with the Java implementation. Other genefu models,
prediction strength and custom centroids are outside this command.

Recheck with Python 3, Java and base R in a private temporary environment.
The [comparison](../../tools/literature/genefu/compare.py) uses the
[original R functions](../../tools/literature/genefu/reference.R) from
the pinned archive. Repeat with each release and use a new report name.

```sh
python tools/literature/genefu/compare.py --jar omicsmatic.jar --model genefu_2.46.0.tar.gz --report check.json
```
