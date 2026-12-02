# Classic Visium RNA matrices

Use `visium-matrix` to filter existing gene-expression counts using recorded tissue calls, export a filtered 10x matrix, and calculate spot and gene summaries. The command runs in Java on Windows or Linux. It requires the count matrix, feature IDs, barcodes, tissue positions and scale factors from the same capture area.

**Original Space Ranger count analysis was skipped.** The authorized Linux host had no licensed Space Ranger executable. Starting from FASTQs and histology images requires the matching vendor release, reference and image inputs. An eligible user can obtain the release through the vendor, install it privately on Linux, then check it with the command below. A missing or mismatched runtime exits with code 3 and prints the required action. Users with deposited classic RNA matrices can run the Java command directly. [Vendor download and terms](https://www.10xgenomics.com/support/software/space-ranger/downloads/eula) · [Recorded runtime check](literature/visium-matrix/ORIGINAL-RUNTIME.json)

```sh
python tools/literature/visium_matrix/check_runtime.py --executable /path/to/spaceranger --expected-version 3.1.1
```

## Process a raw matrix

For a probe-based assay, supply a newline-delimited list of included gene IDs from the matching panel, or replace `--feature-list` with `--probe-set probes.csv`. The CSV must identify each gene and each probe's inclusion status. A gene is selected if at least one probe for it is included. For a poly(A) assay, use `--assay polya` and omit the panel. The position file can be the older headerless CSV or the newer CSV with column names. Plain and gzip inputs are supported.

```sh
java -jar omicsmatic-0.4.1.jar visium-matrix \
  --input-state raw --assay probe --feature-list included-gene-ids.txt \
  --matrix raw_feature_bc_matrix/matrix.mtx.gz \
  --features raw_feature_bc_matrix/features.tsv.gz \
  --barcodes raw_feature_bc_matrix/barcodes.tsv.gz \
  --positions spatial/tissue_positions_list.csv \
  --scalefactors spatial/scalefactors_json.json --out visium-filtered
```

## Apply published QC to a filtered matrix

The paired-mutation study kept spots with at least 500 UMIs and 200 detected features. Use `--input-state filtered` with the deposited features. This example applies the two numerical thresholds. Reproducing the authors' later manual biopsy selection also requires their spot selections. [Study](https://doi.org/10.1038/s41588-026-02673-0) · [GEO sample GSM9779857](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9779857)

```sh
java -jar omicsmatic-0.4.1.jar visium-matrix \
  --input-state filtered --assay probe --min-counts 500 --min-features 200 \
  --matrix filtered_feature_bc_matrix/matrix.mtx.gz \
  --features filtered_feature_bc_matrix/features.tsv.gz \
  --barcodes filtered_feature_bc_matrix/barcodes.tsv.gz \
  --positions spatial/tissue_positions.csv --scalefactors spatial/scalefactors_json.json \
  --reported-version 3.0.1 --out biopsy-spot-qc
```

## Read the results

The output directory must be new. Start with `WARNINGS.md` and `analysis-status.json`. On an invalid matrix or incompatible inputs the command exits with code 2. Check the capture area, dimensions, feature IDs, barcodes, coordinates and assay before rerunning in a fresh directory.

| Output under `results/` | Contents |
| --- | --- |
| `filtered_feature_bc_matrix/` | Gzip Matrix Market counts, feature rows and retained barcodes in input order. |
| `spots.tsv` | One row per input barcode, including off-tissue spots when present. Reports total UMIs across selected genes, detected genes and retention. Pixel row is y and pixel column is x. The high- and low-resolution coordinates use the supplied scale factors. |
| `feature-summary.tsv` | UMI totals, number of retained spots detecting each gene, and average counts after median-library normalization. |
| `summary.json` | Matrix dimensions, retained spots, median library size, MEX header version and the optional reported version. |

The default numerical thresholds are zero. A recorded in-tissue spot with zero counts is retained and contributes zero to the normalized sum. For each gene, the normalized average equals the median retained library size times the sum of its within-spot count fractions, divided by the number of retained spots. An empty selection yields undefined normalized averages. The command supports classic spot RNA matrices. HD bin-level Parquet, image registration, tissue detection and spatial autocorrelation require other workflows.

## Comparisons and provenance

- For GSM9066294, Java reproduced the original filtered matrix from the raw matrix, recorded tissue flags and a 17,943-gene panel obtained independently from GSM9066289. All 13,970,575 nonzero counts across 4,729 retained spots agreed. [Target sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9066294) · [Panel source](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9066289)
- For GSM9779857, all 17,278,793 nonzero entries, 3,698 spot QC and coordinate records, and 19,465 gene summaries agreed with an independent HDF5-based comparison. Across 19,355 rows in the vendor summary, the largest absolute difference in normalized averages was 5.69 × 10⁻¹³. Applying the study thresholds retained 3,678 spots. [Qualification results](literature/visium-matrix/QUALIFICATION.json) · [Reference generations, hashes and recovery](literature/visium-matrix/REFERENCE-GCS.json)
- **Version discrepancy.** The paper and GEO processing text report 3.0.1. All 32 deposited MEX headers report 2.1.0. Sample GSM9779857 also reports 2.1.0 in HDF5. Preserve both values for edition-specific analyses. [Matrix header audit](literature/visium-matrix/P165-MATRIX-HEADERS.json) · [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334067)
- **Command discrepancy.** The human face development study names Space Ranger in the article. Its linked mapping script invokes `cellranger count`. The original Space Ranger command for that record remains unverified. [Authors' mapping script](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/visium/00_mapping/00_cellranger.sh) · [Ten study records](literature/visium-matrix/SPACERANGER-SOURCE-ROLES.json)
