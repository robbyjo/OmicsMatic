# MapMyCells cell-type mapping

Use `mapmycells map` to assign cells in a query AnnData matrix to an Allen reference taxonomy. OmicsMatic invokes the original Allen cell_type_mapper 1.5.5 algorithm, verifies the returned cells against the H5AD, and exports a native Java summary with the assignment, hierarchy and confidence at each level. `mapmycells summarize` also reads an existing Allen extended JSON file without a Python runtime. [Allen mapping documentation](https://github.com/AllenInstitute/cell_type_mapper/blob/d79f2a5a0780170be392da3ba0e7d0eb86a36238/docs/mapping_cells.md) · [Original output schema](https://github.com/AllenInstitute/cell_type_mapper/blob/d79f2a5a0780170be392da3ba0e7d0eb86a36238/docs/output.md)

**If mapping is skipped (exit 3 / SKIP3),** supply readable query, reference and marker files and point `--python` to a Python environment containing the pinned Allen mapper. If installation is unavailable, consult the saved warning and run on a host with the required runtime. **If mapping fails (exit 2 / FAIL2),** read `WARNINGS.md` and `runtime.log`, correct the reported matrix, gene identifiers, taxonomy or command options, and rerun in a new output directory. The Allen license permits noncommercial use under its terms. Commercial use and commercial redistribution require written permission. [Setup and pinned software](RUNTIME.json) · [Original license](https://github.com/AllenInstitute/cell_type_mapper/blob/d79f2a5a0780170be392da3ba0e7d0eb86a36238/LICENSE.txt)

## Install or verify the original runtime

On Linux x86-64, the setup script installs v1.5.5 into a new private prefix and checks the source and installed packages against the runtime inventory. Supply the path to a Python 3.12.3 interpreter, access to the original Allen source and the pinned Python dependencies. A locally restored archive can be passed with `--archive FILE`. If installation is blocked, the setup script reports a skip with the required action. [Installation and verification script](../../../tools/literature/mapmycells/setup_original.py) · [Expected runtime inventory](RUNTIME.json)

```sh
python3 tools/literature/mapmycells/setup_original.py --allow-download --allow-install \
  --python /path/to/python-3.12.3/bin/python3 --expected docs/literature/mapmycells/RUNTIME.json \
  --prefix /private/tools/mapmycells-1.5.5 --out setup-receipt.json
```

## Run the mouse brain mapper

Restore the reference statistics and marker JSON for the same revision. For the studies below, choose the **10x Whole Mouse Brain CCN20230722** reference. Allen’s local mapping recipe for this taxonomy drops the supertype level from direct classification. Its supertype labels are inferred from the assigned descendants. The reference release supplies the matching dated statistics, markers and a 10,000-cell example query. [Pinned input files and restore commands](REFERENCES.json) · [Allen’s original local-mapping recipe](https://github.com/AllenInstitute/cell_type_mapper/blob/d79f2a5a0780170be392da3ba0e7d0eb86a36238/docs/input_data_files/running_online_taxonomies_locally.md)

```sh
java -jar omicsmatic.jar mapmycells map \
  --python /path/to/env/bin/python \
  --query query.h5ad --reference precomputed_stats_ABC_revision_230821.h5 \
  --markers mouse_markers_230821.json --drop-level CCN20230722_SUPT \
  --normalization raw --map-to-ensembl true \
  --seed 11235813 --bootstrap-iterations 100 --bootstrap-factor 0.5 \
  --runners-up 5 --processors 4 --verbose-csv true --out new-mapping
```

Use the private prefix’s `env/bin/python` as `--python`. The H5AD `X` matrix must have cells in rows and genes in columns. Set `--normalization raw` for raw counts and `--normalization log2CPM` for values already transformed as log2(1 + counts per million). Use `--map-to-ensembl true` for mouse gene symbols and `false` for Ensembl IDs. The default gene identifiers come from the AnnData variable index. Use `--gene-id-column` to select a named variable annotation. Supply a fresh output directory for every execution.

| Output | Interpretation |
| --- | --- |
| `mapping.json`, `mapping.csv` | Original Allen results. The JSON includes the complete taxonomy, marker genes and confidence fields. |
| `assignments.tsv` | One row per cell and taxonomy level, in the original cell order, with machine ID, readable name, alias, bootstrap vote fraction, aggregate probability, mean correlation and direct/inferred flag. |
| `runners-up.tsv` | Ranked alternative taxa and their original vote fractions and correlations, when present. |
| `level-summary.tsv` | Counts and average confidence by assigned taxon, including the number of direct and inferred assignments. |
| `query-audit.json`, `cell-id-digest.txt`, `manifest.yaml` | Checks on the query and returned cell identities, runtime, inputs and output files. |

A bootstrap probability is a fraction of marker-resampling iterations. The correlation is calculated within the markers used to discriminate the relevant parent’s children. Treat inferred and directly assigned levels separately when interpreting these quantities. The Java summary preserves the original scores, including valid negative correlations and cases where an inferred assignment has a higher-vote alternative. [Allen confidence definitions](https://github.com/AllenInstitute/cell_type_mapper/blob/d79f2a5a0780170be392da3ba0e7d0eb86a36238/docs/output.md)

To inspect a previously generated Allen result, use the following command. It validates that each cell is unique, every hierarchy level is present, each assigned node belongs to its assigned parent, and the runner-up arrays have matching lengths.

```sh
java -jar omicsmatic.jar mapmycells summarize --input mapping.json --out new-summary
```

## Paper comparisons

**P018, mouse visual cortex.** The authors ran hierarchical mapping twice. The first result guided selection of 19 cortical subclasses. The final GEO Seurat object supplies the original RNA count layer and all four taxonomic names for 21,144 retained nuclei. The study exporter uses the Seurat layer’s feature and cell membership to recover 24,839 genes and 42,185,061 stored counts. The stored features are gene symbols, despite the historical H5AD filenames containing “ensemblIDs.” The replay enables Allen’s identifier conversion. Both 2025 hosted runs predate the pinned v1.5.5 source commit. [Study](https://doi.org/10.1038/s41586-025-09770-w) · [Original code, first and second runs](P018-AUTHOR-CODE.md) · [Author-supplied RNA data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298814)

**P158, mouse brain RNA.** GEO supplies a Parse RNA count matrix for 82,954 cells. Recalculated features and UMIs agree with every deposited metadata row. The independent raw-count comparison excluded 113 technical barcodes, applied inclusive feature and UMI bounds and kept genes detected in at least 20 retained cells. This gave 52,266 cells and 22,865 genes across all ten deposited biological samples. The paper reports nine mice. The authors’ released script applied strict QC inequalities and exported per-sample SCT-corrected counts for hierarchical mapping to the CCN20230722 whole-mouse-brain taxonomy. The historical RNA barcode-to-label table was unavailable. [Author code audit](P158-AUTHOR-CODE.md) · [Study](https://doi.org/10.1038/s41588-025-02368-y) · [GEO RNA matrix and metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299740)

The corrected-count comparison reconstructed the five non-targeting biological samples using the authors’ per-sample SCTransform workflow. On 28,076 cells × 20,339 genes, the independent and packaged Allen runs agreed on all 112,304 cell-level assignments and 108,039 runner-ups, and their output CSV files were byte-identical. These control cells overlap the raw-count comparison above. The original hosted RNA output is unavailable for a historical label check. [Corrected-count commands and scope](P158-RNA-SCT.md) · [Five fits and mapping comparison](P158-RNA-SCT-COMPARISON.json)

**P158, mouse brain chromatin accessibility.** For all 4,647 filtered barcodes in the released non-targeting library, both software routes agreed on 18,588 cell-level assignments. The authors’ default Signac gene-symbol route yielded 18,258 runner-ups. Its historical comparison matched 4,204 of 4,217 deposited subclass names and 4,032 bootstrap probabilities. All 4,217 reconstructed activity totals and detected-feature counts differed from their deposited values. The original gene-level matrix and GTF release remain unavailable. A separate Ensembl-ID control checked the same barcodes and 18,504 runner-ups. [ATAC reconstruction and commands](P158-ATAC.md) · [Default gene-symbol comparison](P158-ATAC-COMPARISON.json) · [Comparison with the deposited labels and activity totals](P158-ATAC-AUTHOR-COMPARISON.json) · [Ensembl-ID comparison](P158-ATAC-ENSEMBL-COMPARISON.json)

The RNA source files and their checksums can be restored from the generation-specific inventory. The following commands prepare the exact inputs used for the comparisons. Use R with Matrix for the Seurat export, and Python with AnnData, NumPy, pandas and SciPy for H5AD preparation. For the P018 export, the reconstructed counts do not contain the stored historical assignments. Those labels are used only for the per-barcode comparison. [Source restoration](STUDY-REFERENCES.json) · [Study preparation and comparison scripts](../../../tools/literature/mapmycells)

```sh
Rscript tools/literature/mapmycells/p018_export.R GSE298814_vc_3.rds p018-export-verified
python tools/literature/mapmycells/study_query.py P018 p018-export-verified P018-query
python tools/literature/mapmycells/study_query.py P158 /path/to/restored/GSE299740-files P158-query-verified
```

## Numerical validation

On the Allen example, the direct and packaged runs agreed for 10,000 cells, 40,000 cell-level assignments and 47,278 runner-up assignments. The original CSVs were byte-identical. [Canonical comparison](ORIGINAL-COMPARISON.json) · [Expected failure and single-draw controls](ORIGINAL-LIMITS.json)

The independent original mapper and packaged entry point also agreed on the complete per-cell records for both paper queries. These included 84,576 P018 cell-level assignments and 64,826 runner-ups, and 209,064 P158 RNA cell-level assignments and 124,265 runner-ups. The verifier checked every Java label, readable name, alias, confidence value, direct/inferred flag and runner-up. At the supertype level, all assignments in these two runs were inferred. [Complete study comparison](STUDY-COMPARISON.json)

| P018 historical taxonomy level | Exact name matches out of 21,144 barcodes | Different names |
| --- | ---: | ---: |
| Class | 21,040 | 104 |
| Subclass | 20,952 | 192 |
| Supertype | 20,722 | 422 |
| Cluster | 20,466 | 678 |

Names are compared literally against the four unsimplified historical fields stored in the GEO object. The reported agreement measures reproducibility across these runs. The deposit does not supply an independently adjudicated cell-type truth set. [Original paper and available evidence](P018-AUTHOR-CODE.md)
