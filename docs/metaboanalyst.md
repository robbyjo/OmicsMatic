# MetaboAnalyst protein abundance comparisons

OmicsMatic can test a two-group abundance matrix, run the original MetaboAnalyst unpaired test functions with explicit preprocessing, or read a published fold-change table and draw a volcano plot. These operations cover the mouse CCN1 co-immunoprecipitation study and the prostate-cancer sgPTGES3 proteomics study. [Mouse paper](https://doi.org/10.1038/s41586-025-09887-y) · [Prostate-cancer paper](https://doi.org/10.1038/s41588-025-02388-8) · [Paper-specific methods and evidence](literature/metaboanalyst-proteomics/SOURCE-ROLES.json)

## Run a comparison

For `test` and `workflow`, supply a tab-separated matrix of features by sample. The first column of the header is `feature`, followed by unique sample IDs. The next line starts with `group` and supplies one of the two group labels for each sample. Subsequent rows begin with a unique feature ID. Each group needs at least two samples. The native Java test operates on a complete normalized matrix and reports the case-minus-control mean difference, t-statistic, degrees of freedom and unadjusted two-sided p-value.

```sh
java -jar omicsmatic-0.4.1.jar metaboanalyst --method test --input normalized.tsv \
  --case sgPTGES3 --control sgGAL4 --variance welch --out native-test
```

To use the original R test function, restore the upstream file whose version you intend to compare. The two qualified revisions are MetaboAnalystR v3.3.0 and its October 2025 source snapshot. They serve as comparison implementations for the 5.0 and 6.0 web analyses. Neither paper supplies a deployed web-server commit. The program checks the source checksum before execution. [Upstream v3.3.0 functions](https://github.com/xia-lab/MetaboAnalystR/blob/70f15f774689a68d605033a8d2ac38968adfbcfb/R/stats_univariates.R) · [2025 functions](https://github.com/xia-lab/MetaboAnalystR/blob/a38922a32b3205906c553aa13b368ab9475b50e2/R/stats_univariates.R) · [Restore commands](literature/metaboanalyst-proteomics/REFERENCE-GCS.json)

```sh
java -jar omicsmatic-0.4.1.jar metaboanalyst --method workflow --input intensities.tsv \
  --case treatment --control control --variance welch --source univ-70f15f7746.R \
  --preprocess knn-log2-quantile --neighbors features --zero missing --out from-intensities
```

| Preprocessing option | Inputs and outputs |
| --- | --- |
| `prepared` | Tests the supplied complete normalized matrix directly. Requires R and the selected source file. |
| `quantile` | Applies `aroma.light::normalizeQuantile` to complete log-scale data before testing. Exports the two medians and the authors’ signed median fold-change convention, oriented case versus control. |
| `knn-log2-quantile` | Filters features missing in more than half of samples, applies `impute::impute.knn` in the selected direction, then log2-transforms and quantile-normalizes. Exports feature exclusions, the ratio of prelog group means, tested matrix, package versions and test results. |

For raw preprocessing, encode missing measurements as blank fields or `NA`. Select how zero entries are interpreted with `--zero missing` or `--zero observed`. Observed zeros require resolution before log2 transformation. Choose `--neighbors features` or `--neighbors samples` to declare the axis used for KNN. Small datasets can lack enough neighbors for the package default of ten. Use an independently prepared matrix if that setting is unsuitable. [Upstream KNN implementations](https://github.com/xia-lab/MetaboAnalystR/blob/70f15f774689a68d605033a8d2ac38968adfbcfb/R/util_missing.R)

For a deposited volcano table, use columns `feature`, `fc`, `log2_fc` and `p`. The native command preserves the supplied values, reports both strict thresholds and writes `volcano.png`. Points use the supplied log2 effect on the horizontal axis and the raw p-value on the vertical axis. [Mouse supplementary data](https://s3.amazonaws.com/pmc-oa-opendata/PMC12823418.1/41586_2025_9887_MOESM3_ESM.zip) · [Prostate figure and abundance sheets](https://s3.amazonaws.com/pmc-oa-opendata/PMC12695660.1/41588_2025_2388_MOESM4_ESM.xlsx)

```sh
java -jar omicsmatic-0.4.1.jar metaboanalyst --method published --input protein-effects.tsv --out published-results
```

## Warnings and required actions

- **Record the threshold used.** Among 1,871 deposited mouse protein rows, 1,330 satisfy raw p < 0.05 and 1,331 satisfy −log10(p) > 1.3. SNAA has p = 0.050019. The supplement contains summary statistics. Repeating the underlying test requires the replicate DIA-NN matrix, preprocessing and a choice of variance model.
- **Use the published prostate table for reported figure values.** Its 3,198 rows include 615 proteins with raw p < 0.05. The associated normalized matrix contains 3,199 proteins, including PXN, which is absent from the figure table. None of the 3,198 overlapping figure p-values matched ordinary Welch tests on that matrix within the deposited precision. RNF168 has a published p-value of 2.8234 × 10⁻⁹ and a recalculated Welch p-value of approximately 2.856 × 10⁻⁴. The authors’ separate R script applies an additional quantile normalization, reports median-based fold changes and stops on HSPD1 when run on this sheet. Five proteins have untestable Welch comparisons after that normalization. Their rows remain in the output. [Authors’ processing script](https://github.com/haolongli87/ptges3_resources/blob/3aeb503348e52b1f0b88d47839427380250c0ea5/masspec_post_process_sgPTGES3/scripts/01_prepare_data.R)
- **Confirm group identities and preprocessing for a new experiment.** The PRIDE file comparison uses numeric run IDs 7–9 and 10–12 as technical groups. Biological interpretation requires an authoritative sample key. The study omits the KNN direction. The qualification explicitly treats zeros as missing and uses feature neighbors. [PRIDE deposit](https://www.ebi.ac.uk/pride/archive/projects/PXD066297)
- **Inspect failed tests and fallback results.** The native test retains an unestimable row as NA. The older upstream snapshot returns NA if its t-test errors. The 2025 snapshot can run a Wilcoxon rank-sum test on that row. Check `original_t_failed`, `WARNINGS.md` and `R.log` before interpreting a statistic.
- **Exit 3** indicates that Rscript, an R package or the selected source is unavailable. Install the dependency named in the warning or log, supply the qualified source and retry in a new output directory. **Exit 2** indicates invalid input, an altered source, or an execution failure. The command withholds incomplete results.

## Upstream protein identification

The catalog now includes eight directly documented uses of four packages across three papers. FragPipe orchestrated protein processing in the CAAP1 and prostate-cancer studies. MSFragger searched tandem mass spectra in both and in a third study. PeptideProphet validated peptide hits in two studies, and ProteinProphet mapped peptides to proteins in the prostate-cancer study. These four runtime integrations remain open. The validated MetaboAnalyst workflow begins with their abundance output. [Paper-by-paper records](literature/metaboanalyst-proteomics/SOURCE-ROLES.json)

## Reproduce the checks

Restore the six public reference objects and verify each listed SHA-256. Download the authors’ `01_prepare_data.R` as `prepare.R` from the commit linked above and verify SHA-256 `ce7f761c8614dabda75528726770ffd6ce6613c2c908122d6c705d665bfce2f8`. Run the comparison in a fresh directory with R, readxl, jsonlite, impute and aroma.light. [Reference objects and restore instructions](literature/metaboanalyst-proteomics/REFERENCE-GCS.json) · [Executable comparison](../tools/literature/metaboanalyst/qualify.R) · [Qualification results](literature/metaboanalyst-proteomics/QUALIFICATION.json)

```sh
Rscript --vanilla /path/to/qualify.R /path/to/omicsmatic-0.4.1.jar
```
