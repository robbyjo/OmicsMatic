# Marker expression summaries in the P040 source code

For a cell-by-marker TSV use the [native Java implementation](../marker-mixture.md). It checks the same two-component case against mclust. The original R workflow is described below.

The standalone R adapter runs two analyses from the authors’ human melanoma imaging scripts. Supply the original `spe_TDLN_Mela.rds` and use a fresh directory for each command. The data contain 870,277 cells and 40 markers. [Catalog and source spans](COMPANION-TOOLS.json) · [Original data and checksums](STUDY-REFERENCES.json)

```sh
Rscript --vanilla tools/literature/p040-spatial/marker_summaries.R group-means --spe spe_TDLN_Mela.rds --out p040-means
Rscript --vanilla tools/literature/p040-spatial/marker_summaries.R snr --spe spe_TDLN_Mela.rds --out p040-snr
```

`group-means` calls scuttle’s `aggregateAcrossCells` using the released level-2 cell phenotype, the `exprs` assay and the 16 rows flagged as type markers. It writes each phenotype’s cell count and each marker’s mean expression to `marker-means.tsv`. The full study comparison covered 304 values from 19 phenotypes. All counts matched independent grouping, and the largest difference from direct base-R means was 1.0 × 10⁻¹⁵. [Author calculation](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd#L68-L72)

`snr` reads the per-cell `exprs` values for each of the 40 markers in the original order. With seed 220224, it fits two Gaussian components through `mclust::Mclust`, allowing the package to choose the variance model. It calculates the mean of the observed values in each assigned class and divides the larger mean by the smaller. The per-marker results in `marker-snr.tsv` retain the selected variance model, BIC, log likelihood, classified cell counts, empirical means, signal, noise, ratio and diagnostics. Figure S1 plots a log2 transformation of that ratio. The article separately describes an image-pixel SNR measurement using Otsu thresholding. [Author mixture-model calculation](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/FigureS1.Rmd#L23-L48) · [Article Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/)

Across all 40 markers and 870,277 cells, the standalone adapter and the independent direct mclust replay selected the same models and class sizes. CD45 and CD3 used the equal-variance model. The remaining 38 markers used separate variances. All 40 BICs, log likelihoods, empirical class means and SNR ratios agreed at the precision written to the tables. Both analysis modes exited successfully. [Full verification and hashes](MARKER-SUMMARIES.json)

The retained tables contain newly calculated group and marker aggregates from the investigators’ CC BY 4.0 deposit. They can be recovered directly from this repository. [304 cell-type marker means](P040-FIG1-TYPE-MEANS.tsv) · [40 marker SNR results](P040-FIGS1-MARKER-SNR.tsv) · [Original study dataset](https://doi.org/10.5281/zenodo.20038486) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Installation and diagnostics

The verified Linux environment uses R 4.5.3, scuttle 1.20.0 and mclust 6.1.4. Set `work` to your private analysis directory and create the pinned R environment using the instructions in the original controls. The environment lock includes scuttle and the Bioconductor object classes. Install the additional CRAN package in a dedicated R library, with the environment’s compiler, R and Rscript on the path. [Environment instructions](ORIGINAL.md#re-run-the-controls) · [mclust on CRAN](https://cran.r-project.org/package=mclust)

```sh
mkdir -p "$work/marker-library"
export R_LIBS_USER="$work/marker-library"
url=https://cloud.r-project.org/src/contrib
curl -fL "$url/mclust_6.1.4.tar.gz" -o "$work/mclust_6.1.4.tar.gz" ||
  curl -fL "$url/Archive/mclust/mclust_6.1.4.tar.gz" -o "$work/mclust_6.1.4.tar.gz"
printf '%s  %s\n' e65b518e31421071c806230849be570ee8e7263ead6fddc9845ee3db1f805217 "$work/mclust_6.1.4.tar.gz" | sha256sum -c - &&
  R CMD INSTALL --library="$R_LIBS_USER" "$work/mclust_6.1.4.tar.gz"
```

**Exit 3 means the analysis was skipped.** Restore the input RDS or install the dependency named in `WARNINGS.md`, then rerun in a fresh output directory. Where installing software is restricted, retain the skip and its recorded reason.

**Exit 2 means a failed or partial analysis.** Read `WARNINGS.md`, `status.tsv` and the marker-specific diagnostic in `marker-snr.tsv` when it exists. Constant or nonfinite expression and unsuccessful mixture fits retain a failed marker row. Valid marker results remain available in the same table. An existing output directory is protected against overwriting and produces a diagnostic on standard error. Correct the input or environment and use a new output directory.

**Exit 0 means the analysis completed.** Consult `runtime.tsv` for the versions, assay size and selected operation. Upstream fit warnings and nonfinite ratios, when present, appear in `WARNINGS.md`.

## Reproduce the comparisons

Set `spe` to the deposited RDS path and use the same private environment. The independent reference computes each mean from individual expression values and replays the authors’ sequential `apply` with direct `Mclust(x,G=2)`. Supply the full deposited SPE or its two-ROI slice to the error-control program; it constructs a 180-cell fault fixture locally.

```sh
base=tools/literature/p040-spatial
Rscript --vanilla "$base/original_marker_reference.R" "$spe" "$work/marker-reference"
Rscript --vanilla "$base/original_marker_controls.R" "$base/marker_summaries.R" "$spe" "$work/marker-faults"
python3 "$base/original_marker_compare.py" p040-means p040-snr "$work/marker-reference" "$work/marker-faults"
```
