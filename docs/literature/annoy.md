# Annoy neighbors and ISS-Patcher count imputation

[To et al., Nature, R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) used Annoy to identify 15 reference neighbors per in situ sequencing (ISS) cell on 155–158 shared genes. They estimated absent features by averaging raw reference counts across those neighbors. The paper's Methods section is titled **ISS-Patcher**.

The [authors’ Python source](https://github.com/Teichlab/iss_patcher/blob/686991c272486dfe43d0bc078d98ac2174aeb55b/iss_patcher/__init__.py#L51-L88) specifies Euclidean distance and ten trees. This adapter calls [Python Annoy](https://github.com/spotify/annoy/tree/v1.17.3) directly. The optional Java transfer computes the unrounded mean corresponding to `get_pbs_X(round_counts=False)`. The ISS-Patcher package defaults to rounding. The paper describes averages without specifying the rounding setting or Annoy version.

## Warnings and required actions

- **Exit 3, SKIP3.** If installation is unavailable, skip this analysis. Restore any missing input file or point `--python` at an environment with Annoy 1.17.3. Follow the instructions in `WARNINGS.md` and retry with a new output directory. The adapter installs nothing.
- **Exit 2, FAIL2.** Check the reported input, options or engine error. Correct it and specify a new output directory. Check stderr if the output path could not be created.
- **Exit 0 with warnings.** The search is approximate. Distances are checked for returned pairs. Review the adequacy of the shared features and the reference before using imputed values. Treat them as estimates. Check `engine.log` for any upstream diagnostics.

## Usage

Use a private Python environment with permission to install [Annoy 1.17.3](https://pypi.org/project/annoy/1.17.3/). Building from source requires a C++ compiler and Python development files. Set `PYTHON` to the interpreter’s path and `JAR` to the executable project JAR.

```sh
"$PYTHON" -m pip install annoy==1.17.3
java -jar "$JAR" annoy neighbors --reference gex.tsv --query iss.tsv \
    --python "$PYTHON" --out search --no-config --no-log
java -jar "$JAR" annoy impute --reference gex.tsv --query iss.tsv \
    --counts absent.tsv --python "$PYTHON" --out projection --no-config --no-log
```

Supply UTF-8 tab-separated tables, optionally suffixed `.gz`. Each starts with `cell` and a unique identifier per row. Query and reference identifiers belong to separate namespaces. Identical identifiers across inputs are eligible to match.

| Input | Remaining columns |
| --- | --- |
| `--reference` | Prepared nuclear RNA features in query order. |
| `--query` | The same ordered shared features. Use distinct, nonempty feature names. |
| `--counts` | One or more genes absent from the ISS panel. Supply raw integer counts from 0 to 2147483647. Include every reference cell exactly once, in any order. Required for `impute` only. |

Prepare each modality separately before running. The [reference preprocessing](https://github.com/Teichlab/iss_patcher/blob/686991c272486dfe43d0bc078d98ac2174aeb55b/iss_patcher/__init__.py#L12-L50) restricts to shared genes, filters cells (default minimum three detected genes), normalizes to median totals, applies log1p and scales features with Scanpy’s `max_value=10`. Supply the retained reference cells’ original raw counts for transfer. The command starts with prepared matrices and omits preprocessing, metadata transfer, rounding and AnnData assembly. All feature values must be finite. To protect the float32 distance calculation use zeros or nonzero magnitudes between 1e−12 and 1e12. Java holds the dense matrices in memory. For large reference gene sets, select the target genes of interest.

The default `--k 15` requires at least 15 reference cells. A smaller `--k` changes the analysis. The adapter keeps Annoy’s default search budget and default build parallelism. Set `--jobs` from 1 to 10 to limit workers. Parallel tree construction can change candidates, so consider `--jobs 1` for repeat runs. The default engine timeout is 3600 seconds. Use `--timeout` to override it.

Both commands write `neighbors.tsv` in query order, with one-based rank, reference cell identifier and Annoy distance. Java checks the number and uniqueness of neighbors, index bounds, ordering and Euclidean distance on the float32 inputs. The `impute` operation also writes `imputed.tsv` with one row per query and one mean per supplied gene. Java uses 64-bit integer sums and a double-precision division. `runtime.tsv` records the Python and Annoy versions and extension hash. `manifest.yaml` records parameters and file hashes. Check `analysis-status.json` before using outputs.

## Reproduce the validation

The verifier uses synthetic numeric matrices. For the comparator only, install NumPy and SciPy alongside Annoy. Run from the repository root. Set `JAVA` to your Java executable and use new paths for work and receipt.

```sh
"$PYTHON" -m pip install numpy==2.5.5 scipy==1.18.1
curl -fL https://raw.githubusercontent.com/Teichlab/iss_patcher/686991c272486dfe43d0bc078d98ac2174aeb55b/iss_patcher/__init__.py -o iss_patcher.py
"$PYTHON" -I -B -X utf8 docs/literature/annoy/verify.py \
    --source iss_patcher.py --java "$JAVA" --jar "$JAR" \
    --work comparison --receipt comparison.json
```

The pilot used Windows x64, Python 3.14.10, Java 21 and Java 17 bytecode. The [Annoy source archive](https://pypi.org/project/annoy/1.17.3/#files) SHA-256 was `9cbfebefe0a5f843eba29c6be4c84d601f4f41ad4ded0486f1b88c3b07739c15`. The verifier checks the authors’ file against SHA-256 `d169f448c186efeafd14a2268082baf7ed9d6ffbc2e2649e2f6d19274de96609` before running just the original `get_knn_indices`, `ckdout_to_sparse` and `get_pbs_X` functions in isolation. It supplies a sparse raw-count matrix through the `.X` attribute. This check covers the selected functions, without installing the full ISS-Patcher environment or replaying the study.

In the pilot, all 120 returned IDs and distances on a 155-feature panel (72 references, eight queries) matched the authors’ function. All 56 imputed values matched ordinary arithmetic means exactly. The largest relative difference from the study code’s float32-weighted means was 5.22e−8. For counts of 0–127 the largest absolute difference was 4.78e−6 or less. For a deliberate integer overflow test with every count set to 2147483647 the reference weights produced a mean about 112 higher than the exact integer. Java retained the exact value.

A second case with 701 references, 25 queries and 12 dimensions checked branching trees and `--jobs 1`. Every one of the 225 IDs and distances matched a separate Annoy call. **Only 172 of those 225 neighbors matched exhaustive search.** This illustrates why approximate results require review. The checks also cover missing Python (exit 3) and insufficient references (exit 2). These fixtures establish software behavior only.
