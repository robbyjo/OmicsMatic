# Drug2Cell original scoring

`drug2cell original` runs the Python package’s `drug2cell.score` on a supplied expression matrix. The two catalogued studies used Drug2Cell without identifying a package release in their primary methods. Releases 0.1.0 and 0.1.1 precede both papers. Version 0.1.2 followed publication and contains a different bundled ChEMBL target dictionary. The default comparison edition is 0.1.0. [Official release history](https://pypi.org/project/drug2cell/#history)

## Runtime

Select the Python executable for a private installation of the release you intend to use. The package and its bundled data use Genome Research Limited’s license. Read the terms before installing or transferring either. The adapter checks the installed version and the source and data file identities before importing Drug2Cell. An absent or mismatched installation produces status 3 and identifies the runtime the user must supply. [License](https://github.com/Teichlab/drug2cell/blob/fbdacba220e608b0e9c3bf0ea63a08969ccc29a1/LICENSE) · [Software documentation](https://drug2cell.readthedocs.io/en/latest/)

```sh
java -jar omicsmatic.jar drug2cell original \
  --edition 0.1.0 --python /path/to/private/env/bin/python \
  --h5ad epithelium.h5ad --sets marker-sets.tsv --export-sets true \
  --out epithelial-scores
```

The expression matrix must already have the transformation appropriate to the analysis. R046’s epithelial notebook scores three supplied marker groups on the active, normalized and log-transformed matrix. A wide TSV with cell identifiers in the first column and distinct gene names in the header also works via `--expression cells.tsv`. The adapter reads TSV values as binary64. For H5AD it reads the selected matrix and its relevant cell/feature axes and preserves the stored matrix dtype in the AnnData input. The installed AnnData release may determine the score output dtype. [R046 paper](https://doi.org/10.1038/s41586-024-07571-1)

## Inputs and choices

| Option | Meaning |
| --- | --- |
| `--sets FILE` | Tab-separated `set` and `gene` columns. Add a `category` column for nested sets. Omit the file to use the installed release's own ChEMBL mapping. |
| `--categories A,B` | Select an ordered list of nested categories, or of set names for a flat mapping. If categories share a set name, the first selected category supplies its members under the release's merge rule. |
| `--layer NAME`, `--use-raw true` | Select an H5AD layer or the raw matrix. These choices are mutually exclusive. When raw was requested and is absent, the original falls back to active X and the adapter reports this. The default is active X. |
| `--method mean` | Default. A cell's score is its mean expression over matching feature columns. A set whose members are absent is omitted. |
| `--method seurat` | Use the original release’s randomized, expression-binned control adjustment. `--n-bins` defaults to 25 and `--ctrl-size` to 50. An explicit `--seed` sets NumPy's legacy random state immediately before scoring. The original has no fixed seed in this function. |
| `--export-sets true` | Write all selected target definitions in reusable long form to `target-library.tsv`, including genes absent from this matrix. For nested definitions, the category column preserves competing definitions of the same set. Check the source terms before sharing an exported library. |
| `--timeout-seconds N` | Time allowed for the original worker, default 3,600. Inspect the run log for a timeout or an input error. |

`scores.tsv` contains the original cell-by-set score matrix. `targets.tsv` records the matched feature columns in the original result’s order. `runtime.json` records the selected matrix, source fingerprint, edition, package dependencies, number of sets and warnings. An undefined original score remains missing (`NA`). Inspect the selected matrix and the availability of control genes if this occurs. Status 2 indicates a malformed input or scoring failure. The wrapper preserves the original exception in the run log.

## Synthetic comparison

The public checker generates 23 artificial cells and 78 expression features. It compares direct calls with the CLI across dense and sparse inputs, an extra raw feature, a named layer, missing membership, nested category priority and seeded background adjustments. It checks the complete score matrix, matched genes and exported membership rows. Run the checker from an eligible installation. Preparation alone requires NumPy, pandas, SciPy, h5py and AnnData.

```sh
python check_original.py --prepare-only --out synthetic-inputs
python check_original.py --edition 0.1.0 --jar /path/to/omicsmatic.jar --out synthetic-comparison
```
