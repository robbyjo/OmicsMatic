# decoupler pseudobulk counts and activity scores

Use `decoupler pseudobulk` to sum single-cell counts by sample and optional cell group in Java. Select the edition used by the study. The human neural organoid atlas reports 1.4.0 and the human gut atlas reports 1.5.0. The ULM and MLM commands run the corresponding functions from decoupler 1.5.0. [Neural organoid atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) · [Gut atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/)

## Sum counts

This command groups cells by donor and cell type. It uses the organoid study’s minimum of ten cells and 1,000 counts. Choose a new output directory for each run.

```text
java -jar omicsmatic.jar decoupler pseudobulk --edition 1.4.0 --counts counts.tsv.gz --metadata cells.tsv --cell-col cell --sample-col donor --group-col cell_type --min-cells 10 --min-counts 1000 --out pseudobulk
```

In the dense count table, the first column contains unique cell IDs and the remaining column headers name genes. Each matrix cell requires a unique matching metadata row. For sparse data, replace `--counts` with `--mtx matrix.mtx.gz --features features.tsv.gz --barcodes barcodes.tsv.gz`. The coordinate matrix is genes by cells. The headerless feature table uses its first column as the gene ID. The barcode file supplies one ID per cell. Repeated coordinates are summed before calculating the fraction of cells expressing each gene.

To use an AnnData object, select the cells, assay and features used by the analysis. This example exports a raw count layer from the selected object.

```python
from scipy import sparse
from scipy.io import mmwrite

mmwrite("matrix.mtx", sparse.coo_matrix(adata.layers["counts"].T))
adata.var_names.to_series().to_csv("features.tsv", sep="\t", header=False, index=False)
adata.obs_names.to_series().to_csv("barcodes.tsv", sep="\t", header=False, index=False)
adata.obs[["donor", "cell_type"]].to_csv("cells.tsv", sep="\t", index_label="cell")
```

Omit the group option to aggregate by sample alone. Use `--group-cols type,site` for a joint group. Both releases default to ten cells, 1,000 counts and float32 output counts. The lower bound on each threshold is one. The gut study’s released script passes its own defaults of ten cells and zero counts, giving an effective minimum of one count. Some study contrasts use two cells. Set the thresholds for the contrast you intend to reproduce. [Released analysis](https://github.com/Teichlab/PanGIAtlas/tree/55e0f463eafb240c5b65f49c89c028c5de9b3287)

| Output | Contents |
| --- | --- |
| `counts.tsv` | Pseudobulk profiles by retained genes. |
| `proportions.tsv` | Fraction of cells with a nonzero value per gene and profile. |
| `profiles.tsv` | Profile name, sample, group, number of cells and total input counts. |
| `membership.tsv` | Cell IDs contributing to each retained profile. |
| `metadata.tsv` | Sample and group metadata that are constant within all input combinations, with profile QC totals. |

Optional gene prevalence filtering needs both `--min-prop` and `--min-samples`. A gene can qualify in any group. `--dtype float64` changes count output precision. For ordinary raw counts keep the default input checks. `--skip-checks true` accepts signed finite inputs. Releases 1.4.0 and 1.5.0 treat a negative profile total differently.

## Estimate activity

Supply an observations-by-targets TSV with observation IDs in the first column and a network TSV with source, target and weight columns. The gut atlas transcription-factor notebook specifies CollecTRI ULM on DESeq2 log2 fold changes (the `log2FoldChange` column), with one cell type per observation. Its deposited model cell has no recorded execution or output. A separate notebook records an executed MLM cell for ligand–receptor factor loadings with LR–PROGENy weights and an `interaction` target column. [Authors’ notebooks](https://github.com/Teichlab/PanGIAtlas/tree/55e0f463eafb240c5b65f49c89c028c5de9b3287)

```text
java -jar omicsmatic.jar decoupler ulm --matrix statistics.tsv --network collectri.tsv --python /path/to/venv/bin/python --out tf-activity
java -jar omicsmatic.jar decoupler mlm --matrix loadings.tsv --network lr_progeny.tsv --target-col interaction --python /path/to/venv/bin/python --out lr-activity
```

Configure a Python environment with decoupler 1.5.0 and its compatible dependencies. Pass the interpreter through `--python` or `DECOUPLER_PYTHON`. The commands write estimates, p-values and runtime information. [decoupler 1.5.0 distribution](https://pypi.org/project/decoupler/1.5.0/)

The comparison environment used Python 3.12.3. In a dedicated environment, install the versions used for validation with the following command.

```text
python -m pip install decoupler==1.5.0 numpy==1.26.4 pandas==2.2.3 scipy==1.11.4 numba==0.59.1 anndata==0.10.8
```

The [pseudobulk reference script](literature/decoupler/upstream_oracle.py) and [Java comparison](literature/decoupler/verify_pseudobulk.py) check both cited releases. The [activity reference](literature/decoupler/activity_oracle.py) and [packaged activity comparison](literature/decoupler/verify_activity.py) check the original 1.5.0 methods. The [validation guide](literature/decoupler/UPSTREAM-VALIDATION.md) gives the commands and numerical comparisons.

**If a run skips or fails**, read `WARNINGS.md` and `analysis-status.json` in the output directory. Exit 3 identifies a missing input or runtime. Restore that file or configure the specified environment. Exit 2 identifies an input, model or execution error. Correct the reported cause and rerun in a fresh directory. A completed pseudobulk run with zero retained profiles or genes also writes a warning. Check the input count layer, labels and thresholds before using that result.
