# Tangram spatial mapping

The `tangram` command runs the original `tangram-sc` 1.0.3 optimizer on single-cell and spatial AnnData expression matrices. Choose cell mode for a map from reference cells to spatial locations. Choose cluster mode to map expression aggregated by an observation label. The installed Python package runs the mapping, label projection and optional gene projection. The separate Java `project-cell-annotations` operation accepts an existing map. [Broad source](https://github.com/broadinstitute/Tangram/tree/5026048e8d057f1f54ec26fa9115c693a4caf09d) · [Released wheel and BSD-3 license verification](literature/tangram/SOURCE.json)

The complete mouse benchmark, held-out-gene comparison and marker-ranking control all matched the original program numerically. [Study controls and reproduction commands](literature/tangram/MAPPING-RESULTS.md)

## Spatial cell-type scores

```bash
java -jar omicsmatic.jar tangram --reference section-reference.h5ad --spatial section.h5ad \
  --mode clusters --annotation cell_types_cleaned --rank-markers 100 \
  --density-prior rna_count_based --epochs 500 --device cpu --seed 42 --out section-map
```

The facial atlas notebooks rank the top 100 genes for each cleaned reference label with Scanpy on `.X`, combine the distinct gene names, run Tangram preprocessing, fit for 500 epochs, and project the labels. A1 uses the default device. B1 and D1 specify CUDA device 0. The example selects CPU and a seed for repeatability. The notebooks omit the random seed, and the paper gives no Tangram version. Reproducing an individual section also requires its exact input cell selection, expression representation and cleaned labels. [Author notebooks](https://github.com/TBouderlique/human_face_development/tree/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/visium) · [Study methods](https://doi.org/10.1038/s41588-026-02748-y)

`results/mapping.h5ad` stores the source-row by spatial-location mapping probabilities and the original training history. `results/cell-type-scores.tsv` lists locations as rows and the supplied labels as columns. Scores sum the mapping weights for source rows that carry each label. Their scale depends on the mapped source rows. Tangram’s RNA-count density prior uses each location’s share of total spatial expression in `.X`. With this prior, release 1.0.3 converts a zero density penalty weight to one. In cluster mode the default `--scale true` aggregates reference expression by summing within labels.

## Expression projection

```bash
java -jar omicsmatic.jar tangram --reference cells.h5ad --spatial measured.h5ad \
  --mode cells --markers training-genes.txt --project-genes true --device cpu \
  --seed 42 --out gene-map
```

Supply one training gene per line. Tangram lowercases names, makes gene identifiers unique and excludes all-zero genes in preprocessing. The resulting `gene-expression.h5ad` contains predicted expression for the reference genes and records the training-gene flag. Reserve excluded genes for independent accuracy assessment where measured values are available. With `--prepared true`, both H5AD inputs must already carry matching Tangram training genes, overlap genes and the appropriate density prior. The mouse brain study combined Tangram with TISSUE and an independent SpaGE predictor. This command provides the Tangram model and projection step. [Mouse study](https://doi.org/10.1038/s41586-024-08334-8)

## Runtime and warnings

Select an installed environment with `--python /path/to/python`. The CLI also checks `~/.local/opt/omicsmatic/tangram/1.0.3/bin/python`. In a compatible isolated environment, install the PyPI package `tangram-sc==1.0.3`, PyTorch, Scanpy and AnnData. The qualification host uses a private Python 3.8 overlay on Scanpy 1.9.8 and AnnData 0.9.2, with verified PyTorch 1.13.1 CPU wheels. [Reproducible installation for this stack](../tools/literature/tangram/setup_cpu.sh)

**Exit 3 skips the analysis** if Python, the original package edition, required imports or the requested CUDA device are unavailable. Select a compatible interpreter or CPU and retry in a new output directory. **Exit 2** indicates failed inputs, numerical results or execution. Read `WARNINGS.md` and `tangram.log` for the reason and corrective action. `results/runtime.json` reports actual versions, settings and dimensions for successful runs. The command hashes its inputs and verifies them again after successful execution. Use a positive seed for repeated stochastic fits. Tangram 1.0.3 ignores optimizer seed zero.

## Independent annotation projection

```bash
java -jar omicsmatic.jar tangram project-cell-annotations --mapping section-map/results/mapping.h5ad \
  --spatial section.h5ad --annotation cell_types_cleaned --out projected-labels
```

This operation projects an existing mapping onto spatial locations in Java. Consult `tangram project-cell-annotations --help` for its supported H5AD encodings and optional threshold.

The public facial atlas comparison covers the periocular and anterior Visium sections and reports differences between the available references and the author notebooks. [Section results and replay](literature/tangram/P094.md)
