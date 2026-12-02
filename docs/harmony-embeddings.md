# Harmony correction of cell embeddings

`cell-embed --method harmony` accepts an embedding table with one row per cell and one column per component. Its first column must be `obs_id`. Supply a metadata table with the same unique identifiers and the batch covariates to correct. The command joins by identifier, preserves input cell and component order, and writes corrected coordinates to `results.tsv`.

On Linux, install the tested Python package into a new private environment and select its interpreter.

```sh
python3 tools/literature/install_cell_dependencies.py --profile harmony --environment "$PWD/harmony-env" --report "$PWD/install-report" --allow-install
java -jar omicsmatic-0.4.1.jar cell-embed --method harmony --engine python --python "$PWD/harmony-env/bin/python" --matrix pcs.tsv --metadata cells.tsv --batch donor --seed 0 --out donor-corrected
```

To adjust two categorical variables with a specified diversity penalty for each, use the covariate order in the command.

```sh
java -jar omicsmatic-0.4.1.jar cell-embed --method harmony --engine python --python "$PWD/harmony-env/bin/python" --matrix pcs.tsv --metadata cells.tsv --batch-columns donor,sequencing_batch --theta 1,2 --iterations 20 --seed 1 --out joint-correction
```

Use `--theta 0` for a reported zero diversity penalty. `--clusters K` and `--iterations N` set the upstream cluster count and maximum correction iterations. Omitted settings use harmonypy’s defaults. The command runs with one compute thread and defaults to seed 1. `session.json` records the engine versions, supplied parameters, covariate order, group counts and objective history. The existing R command uses `--engine r`, an explicit R installation and R Harmony 2.0.5. Historical R releases and Seurat, Pegasus or Scanpy wrapper behavior need their own qualification.

**Warnings and required actions**

- A missing interpreter or incompatible optional package returns exit 3. Read `WARNINGS.md` and supply a supported Python with harmonypy 2.1.0, or skip the dependent analysis. The project’s private Linux installer supports hosts without `ensurepip` if their system pip supports `--python`.
- Invalid metadata or parameters return exit 2. Check for missing, repeated or blank cell IDs, missing batch labels, and duplicated column names. Every supplied covariate must have at least two observed levels. For a small dataset where the upstream cluster default rounds to zero, supply an explicit valid `--clusters`. Retry with a new output directory.
- A corrected embedding alone cannot demonstrate that technical and biological differences were separated. Check donor, condition and batch membership before interpreting an integrated result. The existing matrix limit is 100,000 observations and 256 components; a larger whole-cohort rerun remains open.
- Three catalog papers used Revvity Harmony microscope software. Another used Harmony-PyTorch 0.1.7 in an optional reference classifier. Both tool entries remain pending.

The upstream PBMC fixture comprises 3,500 cells from three donors and 30 PCs. Two barcodes recur across donors. The comparison uses donor and barcode together as the cell ID and deliberately reverses the metadata rows. All 315,000 corrected values across three profiles matched direct harmonypy. All 30 components passed the authors’ Pearson correlation threshold of 0.99 against their independent R reference matrix, with a minimum of 0.998439. The C++ port and R reference are compared by correlation; the direct Python checks compare exact coordinate values. [Upstream regression](https://github.com/slowkow/harmonypy/blob/19de40ddfb67d6733ea0ce969f0ede3e282198d8/tests/test_harmony.py) · [Comparison results](literature/harmony-embeddings/QUALIFICATION.json) · [GCS restore commands](literature/harmony-embeddings/REFERENCE-GCS.json) · [Paper-level uses](literature/harmony-embeddings/SOURCE-ROLES.json)
