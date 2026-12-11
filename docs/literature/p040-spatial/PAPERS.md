# Human melanoma spatial proteomics in P040

The study used imaging mass cytometry to measure cell phenotypes, tissue neighborhoods and distances in human lymph nodes. Its Methods name imcRtools 0.1.8 for graph, interaction, neighborhood and distance calculations. The researchers also inspected marker intensities and cell labels with cytomapper. The paper leaves the cytomapper version and manual gate boundaries unspecified. [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) · [Authors’ code](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/tree/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d)

**Warnings and recovery.** Restore the three published R objects and use their exact sample identifiers when comparing images, cells and masks. The article reports 372 regions of interest. The deposited cell object and both image lists have 352 distinct regions. Use the supplied comparisons on those 352 regions. The original operator’s gates and an exact 0.1.8 installation remain unresolved. Use an explicit image or gate selection and record the R version. [Reference restore instructions](STUDY-REFERENCES.json) · [Command guide](README.md)

## What can be checked in the deposited study

The spatial object contains 40 marker rows and 870,277 cells. Its four saved graphs include 5,022,876 directed Delaunay edges and 9,180,642 edges in a separate graph named `neighborhood`. Figure 1 uses these for different summaries. Each ROI has a numerical `sample_id` and an image `ID` such as `P016_8`. The public cell export preserves both, together with the original column name, mask object number, centroid and cell type. [Deposited R objects](https://zenodo.org/records/20038486) · [Methods and code provenance](STUDY-SOURCES.json)

The four Figure 1I plots compare percentages per ROI in the stage III paracortex after the authors’ P025 exclusion. The numerator for the two CD8 panels is the number of cells of the indicated phenotype assigned to a CD8–dendritic-cell dyad. For the two macrophage panels, the numerator counts macrophages within the indicated distance of a dyad. Each denominator is the number of cells of that phenotype in the ROI. The notebook uses strict inequalities at 15 and 30 µm. The table uses the deposited dyad flags and distances. [Figure 1 notebook](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd)

| Figure 1I measurement | Disease-free ROIs | Recurrence ROIs | Median %, disease-free | Median %, recurrence | Welch p | Published p |
|---|---:|---:|---:|---:|---:|---:|
| Non-naive CD8 cells in a dyad | 28 | 24 | 12.31 | 25.41 | 0.00008886 | 0.000089 |
| Naive CD8 cells in a dyad | 30 | 24 | 8.64 | 23.56 | 0.001243 | 0.0012 |
| Macrophages <15 µm from a dyad | 30 | 24 | 11.44 | 22.42 | 0.0004641 | 0.00046 |
| Macrophages <30 µm from a dyad | 30 | 24 | 29.88 | 56.06 | 0.00005418 | 0.000054 |

All four Welch p-values agree with the published rounding. All four equal-variance Student p-values fall outside those rounding intervals. The workbook labels the procedure Student’s t-test and the notebook requests `t.test` with the default variance setting. Regions P014_SC_04 and P014_SC_05 lack a qualifying non-naive CD8 observation in this comparison. The other three comparisons use the workbook’s full 30 disease-free and 24 recurrence ROIs. [Workbook cells and values](P040-FIG1I-PUBLISHED.tsv) · [Statistical source and recovery](STUDY-REFERENCES.json)

The final packaged Java dyad analysis reproduced all 214 ROI percentages from the deposited annotations. Both sets of percentages produced byte-identical test tables. In six fields selected in the authors’ Figure 1E and Extended Data Figure 1 code, the Java marker review matched independent reductions of all 624,160 cell–marker records across 15,604 segmented objects and all 40 channels. The largest absolute mean difference was below 4 × 10⁻¹⁸ in the stored intensity units. [Figure 1I validation](FIG1I-VALIDATION.json) · [Marker comparison](MARKER-VALIDATION.json)

The cell-annotation notebook is empty at the cited repository revision. The image notebooks provide plot calls, selected ROIs, channels and display settings. This allows a direct comparison of visualization and measurement. Inferring the operators’ historical thresholds or comparing their unreleased sequence of manual decisions would require their saved gates. [Cytomapper operations](CYTOMAPPER.md) · [imcRtools operations](IMCRTOOLS.md)

## Figure 1F neighborhood areas

The released clustering code gave the same numeric cluster assignments in direct R and in the packaged command for all 171,085 cells from 59 stage III paracortex ROIs. Cluster 2 occurred in 34 disease-free and 23 recurrence ROIs. The per-ROI area comparison gave Welch p = 0.911 and pooled Student p = 0.903. The workbook reports p = 0.000082. The original plot’s saved neighborhood object is unavailable. [Fixed-ID cluster comparisons](IMCRTOOLS-FIG1F.json)

The source notebook’s P025 filter on `Patient.ID` leaves the cohort intact. Applying the filter to `ROI.ID` before clustering removes 12,770 cells and five ROIs. In that sensitivity analysis, cluster 2 occurred in 24 disease-free and 20 recurrence ROIs and gave Welch p = 0.691. Both comparisons retain the numeric cluster labels returned by R. The two reconstructed Figure 1E neighborhood overlays reproduced the original renderer on these reconstructed labels across 1,500,000 RGB values. [Cohort sensitivity](IMCRTOOLS-FIG1F.json) · [Overlay comparison](CYTOMAPPER-K10-RECONSTRUCTION.json)

## Methods in the released analysis code

Eight additional packages have line-linked scientific roles in the imaging scripts. These include scuttle for mean marker expression by phenotype and mclust for a two-component model fitted to per-cell marker expression. The article Methods describe an Otsu threshold applied to pixels for signal-to-noise estimation. Preserve that distinction when interpreting the code. [Package roles and source lines](COMPANION-TOOLS.md)

## Replaying the authors’ image panels

The packaged cytomapper renderer matched all 417 raster images produced by replaying the original notebook against the complete deposited cell object. Figure 1E contributes two marker composites and two phenotype images. Figure 1J contributes seven views for each of 59 regions. All 312,750,000 RGB component values matched. The two reconstructed neighborhood overlays described above are a separate comparison. [Complete image comparisons](CYTOMAPPER-VALIDATION.json) · [Private study archive and restore instructions](CYTOMAPPER-ARCHIVE.json)

**Preserve the original cell order when reproducing distance colors.** Cytomapper 1.22.0 assigns default colors in the order that annotation values first occur. Restricting cell annotations to a single region changed both distance-related views in each of three tested regions, even when the factor levels were retained. Pass the full cohort annotations in their original order, along with the selected image and mask. [Single-region comparison](CYTOMAPPER-ROI-SUBSET-CONTROL.json) · [Command examples](CYTOMAPPER.md)
