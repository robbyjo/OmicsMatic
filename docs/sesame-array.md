# Mouse methylation arrays with SeSAMe

The `sesame-array` command processes paired red and green MM285 IDAT files with SeSAMe 1.12.9 and sesameData 1.12.0. For four public samples the original pipeline and the study's deposited beta matrix agreed across 297,415 probes per sample, including every missing value. [Mouse methylome study](https://doi.org/10.1038/s41588-025-02419-4) · [GSE275151](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275151)

## Run

Supply a TSV with columns `sample` and `prefix`. Each prefix is the absolute path or the path relative to the sheet before `_Grn.idat` and `_Red.idat`. Each channel may be gzip-compressed. Restore the MM285 annotations as described below. On the project Linux host the tested R library is `$HOME/.local/opt/omicsmatic/sesame/1.12.9/library`.

```sh
java -jar omicsmatic.jar sesame-array --samples samples.tsv --annotations resources \
  --r-library "$HOME/.local/opt/omicsmatic/sesame/1.12.9/library" --out beta-run
```

The results include a sample-to-file index, 45 original QC metrics per sample, compressed probe-level beta tables, and RDS files retaining the original precision and missing values. Passing the IDAT prefix to `openSesame` selects the historical raw-file preprocessing pipeline. Each array runs independently. `manifest.yaml` records hashes of the inputs, annotations and outputs.

## Sample QC

The study removed samples that were outliers on all three of missing counts, mean intensity and probe success. It did not specify the precise success calculation or quantile convention. Supply `--qc-success nonmissing` or `--qc-success detection` during processing or run the Java operation on an existing QC table.

```sh
java -jar omicsmatic.jar sesame-array --qc-table beta-run/results/qc.tsv \
  --qc-success detection --out detection-qc
```

The table requires `sample`, `num_probes`, `num_na` and `mean_intensity`. Detection-based success also requires `num_nondt`. Java computes success as one minus the selected failed-probe fraction. Each threshold uses the available values for that metric and R type-7 quantiles. An exclusion requires a missing count strictly above the 95th percentile and both intensity and success strictly below their 5th percentiles. Decisions are reported separately for every sample.

**Missing detection values require review.** All four original `sesameQC` calls returned `NA` for `num_nondt`. Detection-based decisions for those arrays are `unassessable`. Inspect the original QC metrics before choosing the success definition or excluding samples. The 567 deposited arrays include samples outside the paper’s final set of 548.

## Copy number

Use `--cnv-controls pairs.tsv` with columns `target` and `control`, repeating the target for each normal reference sample. Supply all targets and controls in the sample sheet. The mouse workflow takes the log2 ratio of target raw total intensity to the arithmetic mean for the specified controls, then applies the archived SeSAMe binning and DNAcopy segmentation helpers on mm10. Invalid or missing intensity ratios remain missing. Each target has a segment TSV and an RDS with probe ratios, bin coordinates, bin signals and segment statistics. The default CBS seed is 1977. Set `--seed` to select a different seed.

**Choose reference samples that match the experimental design.** The paper describes separate female, male and FFPE references. Its precise memberships and modified mouse segmentation script were unavailable. The four-array comparison used one tumor and two illustrative normals. It validates computation under the stated choices. Reproducing the authors’ original calls requires their group assignments and script.

## Install and restore

On another Linux system with R, a working R build toolchain and the packages' declared CRAN/Bioconductor dependencies, run the source-locked installer. The qualification used R 4.6.2. Review any installation error for the named system or R package dependency, install it if permitted and repeat. The package lock records each source URL, version and SHA-256. [Package lock](literature/sesame-studies/PACKAGE-LOCK.json) · [Installer](../tools/literature/sesame/install.py)

```sh
python3 tools/literature/sesame/install.py --library "$HOME/.local/opt/omicsmatic/sesame/1.12.9/library"
```

The reference record contains two generation-pinned GCS archives. Choose `mm285-resources` for the five required annotation objects. To repeat the public comparison, also obtain `GSE275151-four-arrays`, which includes the paired IDATs and a four-column projection of the original deposited matrix. Restore each in a fresh directory using the URI, generation and SHA-256 from the record. Each member also has its original URL and digest. [Reference manifest](literature/sesame-studies/REFERENCE-GCS.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/sesame-1.12.9/63d39da6ab40b2fb/mm285-resources.tar.gz#1796371940988373' annotations.tar.gz
echo '63d39da6ab40b2fb4b6a72a2f28b42085a6d09951efabaab109cacec269b6f38  annotations.tar.gz' | sha256sum -c -
mkdir resources
tar -xzf annotations.tar.gz -C resources
```

**Exit 3 means analysis was skipped.** Restore the exact references or install the specified R packages and pass their location. **Exit 2 means the inputs or execution failed.** Inspect `WARNINGS.md` and `R.log`, correct the cause and retry in a new directory. The original package on the qualification host warned that ggplot2 replaced an imported `element` function. Its complete warning is retained in the run log.

## Repeat the comparison

Extract both verified archives into a new directory. Set `JAR` to the absolute executable JAR path, set `R_LIBS_USER` to the matching library, then invoke the qualification script from that directory. It compares all QC entries, all betas, independent CN output and R-derived QC decisions. It also exercises missing dependencies and invalid inputs. [Qualification script](../tools/literature/sesame/qualify.sh) · [Comparison results](literature/sesame-studies/QUALIFICATION.json) · [Reviewed paper contexts](literature/sesame-studies/SOURCE-ROLES.json)
