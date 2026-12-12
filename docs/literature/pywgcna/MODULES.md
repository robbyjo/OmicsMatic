# PyWGCNA module discovery

`pywgcna modules` runs the released PyWGCNA 2.2.1 `WGCNA.preprocess(show=False)` and `WGCNA.findModules()` methods. These methods filter expression, select a soft-threshold power, calculate adjacency and topological overlap, cut the gene dendrogram and merge modules by eigengene dissimilarity. The command exports the final assignments and sample eigengenes returned by those methods. [PyWGCNA 2.2.1 distribution](https://pypi.org/project/PyWGCNA/2.2.1/) · [Upstream API](https://mortazavilab.github.io/PyWGCNA/html/api.html)

Install the release and its dependencies in a Python environment with Python 3.10 or newer, then pass that interpreter to OmicsMatic.

```sh
python -m pip install PyWGCNA==2.2.1
python -m pip check
java -jar omicsmatic.jar pywgcna modules --expression expression.tsv.gz \
  --python /path/to/environment/bin/python --out module-results
```

### Expression and settings

The first TSV header must be `sample`. Each remaining header is a gene identifier, and each data row begins with a sample identifier. Plain UTF-8 TSV and gzip-compressed TSV with a `.gz` suffix are supported. Identifiers are case-sensitive and must be unique within their axis. Numeric-looking identifiers and the literal identifier `NA` are preserved. Supply expression on the intended scale. The command passes empty expression cells, `NA` and `NaN` to the original method as missing values. Infinite expression is rejected.

| Option | Default | Effect |
|---|---|---|
| `--tpm-cutoff` | 1 | Keep each gene if at least one sample strictly exceeds the cutoff, followed by the original quality filters. |
| `--sample-cut-height` | Infinity | Cut the sample tree at this height and keep the original cluster numbered zero. |
| `--powers` | 1–10, 11, 13, 15, 17, 19 | Comma-separated positive integer candidates for soft thresholding. |
| `--r-squared-cut`, `--mean-cut` | 0.9, 100 | Select the smallest candidate with fit R² above the cutoff and mean connectivity at or below its limit. |
| `--network-type` | `"signed hybrid"` | Pearson network type. Also accepts `signed` and `unsigned`. |
| `--tom-type`, `--tom-denom` | `signed`, `min` | Topological overlap type (`signed` or `unsigned`) and denominator (`min` or `mean`). |
| `--min-module-size`, `--deep-split` | 50, 2 | Minimum dynamic tree-cut cluster size and sensitivity from 0 to 4. The release uses `pamRespectsDendro=False`. |
| `--merge-cut-height` | 0.2 | Merge modules at the original eigengene dissimilarity cut height. |

### Reading the result

| File | Contents |
|---|---|
| `modules.tsv` | Retained genes in upstream order, their initial dynamic colors, final merged colors and original numerical module labels. |
| `eigengenes.tsv` | Retained sample IDs and the source-ordered `ME<color>` columns. The original method excludes the grey unassigned group from these columns. |
| `soft-threshold.tsv` | Every tested power, scale-free topology fit R², slope, truncated R², and mean, median and maximum connectivity. |
| `samples.tsv`, `genes.tsv` | Every original input identifier, in its original order, with a `retained` flag. |
| `runtime.json` | Selected power, threshold outcome, settings, input and output sizes, module count, package versions and scientific source hashes. |
| `status.tsv`, `manifest.yaml`, `original.log` | Completion state, checksums and upstream diagnostics. |

Module colors and numerical labels belong to the particular fitted network. Use gene membership to compare modules between independently fitted networks.

**Warnings and actions.** A successful run can write `WARNINGS.md` when no power passes both criteria or a power-fit statistic is non-finite. Inspect the full fit table. PyWGCNA itself chooses the candidate with the highest scale-free topology fit when its criteria are unmet.

**Exit 3** records a skipped run. Supply a readable expression matrix and a working Python environment with the pinned release, then retry with a new output path. **Exit 2** records an input or model failure. Read `WARNINGS.md` and `original.log`. If the model already tested powers, `partial-soft-threshold.tsv` preserves that intermediate result. Small or nearly single-module datasets can reach an error in the released tree-cut or merging code. Review the data and chosen module parameters before rerunning. A completed run requires finite eigengenes, a consistent retained sample and gene roster, and matching original module colors and labels.
