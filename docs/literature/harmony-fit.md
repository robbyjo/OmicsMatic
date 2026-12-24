# Harmony batch correction in Java

Use one row per cell with the original, uncorrected embedding coordinates. This command fits the [harmonypy 0.0.10 algorithm](https://github.com/slowkow/harmonypy/blob/v0.0.10/harmonypy/harmony.py) in Java. It needs no Python or R installation. Use an explicit engine to keep the version clear.

| Engine | Profile |
| --- | --- |
| `--engine java` | harmonypy 0.0.10 with dense double-precision [scikit-learn 1.3.2 initialization](https://github.com/scikit-learn/scikit-learn/blob/1.3.2/sklearn/cluster/_kmeans.py) |
| `--engine python` (default) | Original harmonypy 2.1.0 adapter |
| `--engine r` | Original R harmony 2.0.5 adapter |

The engines can give different fits. Harmony-PyTorch, cellHarmony and Harmony imaging are separate tools. Supply PCA or other appropriate coordinates to this command. It does not calculate expression normalization, PCA, neighbors or UMAP.

## Correct separate donor and batch effects

```sh
java -jar build/cli/omicsmatic-0.4.1.jar cell-embed --method harmony --engine java --matrix pcs.tsv --metadata cells.tsv --batch-columns donor,batch --theta 1,2 --lambda 1,0.5 --sigma 0.17 --clusters 8 --seed 42 --iterations 10 --out corrected --no-config
```

Use UTF-8 TSV inputs with `obs_id` first. Example headers and the first two rows follow. The command needs at least four cells and enough distinct directions to initialize the selected cluster count.

`pcs.tsv`

```text
obs_id	PC1	PC2	PC3
cell001	1.24	-0.54	0.20
cell002	0.45	0.88	-1.67
```

`cells.tsv`

```text
obs_id	donor	batch
cell002	D2	B1
cell001	D1	B2
```

- Match the complete set of unique IDs in both files. Metadata may be in any order. Use complete categorical values. Literal strings such as `NA` are labels. Resolve missing annotations before fitting.
- Use `--batch donor` for one column or `--batch-columns donor,batch` for two additive covariates. Each needs at least two distinct levels. Keep groups of biological interest out of the correction unless removing their effect is intended. Check for confounding with the chosen batch variables.
- `--theta` controls the diversity penalty and can be zero. `--lambda` is strictly positive and controls the ridge penalty. For either, supply one value or a comma-separated list in column order. Both default to 1. Positive scalar `--sigma` defaults to 0.1.
- The default seed is 0. Use a nonnegative 32-bit signed integer. By default the cluster count is the smaller of 100 and the cell count divided by 30 rounded to the nearest even integer on ties. For a small matrix choose at least two clusters explicitly. The outer iteration limit defaults to 10.

## Read the result

**Check `WARNINGS.md` when present, `analysis-status.json` and `objective.tsv` first.** The signed stopping rule can stop on an objective increase. The Java command warns separately about that case and about reaching the iteration limit without satisfying the rule. Inspect the trajectory and sensitivity to seed and parameters before using either result. An upstream match alone does not establish biological validity.

- `results.tsv` contains corrected coordinates with the original cell order and column names. Correction fits a weighted ridge regression per cluster, preserves the intercept and removes the membership-weighted category effects from the original coordinates.
- `memberships.tsv` contains soft cluster weights. These are internal model weights. Cell-type labels require separate evidence.
- `objective.tsv` starts at iteration zero. Each subsequent row records the objective after clustering and the zero-based last clustering round. `manifest.yaml` records the input hashes, parameters and stopping status.

**SKIP3** means restore the missing file or dependency. If installation is prohibited, skip the dependent analysis. **FAIL2** means check the identified input, degeneracy or option and retry in a new directory. Failed fits publish no coordinate tables. For the initial normalization this profile divides each cell by its signed maximum before unit normalization. A maximum of zero is invalid, including a nonzero row whose other entries are negative. Review the supplied coordinates and preprocessing. Avoid changing or silently dropping cells to force a result.

## Limits and reproducibility

Use 4 to 250,000 cells, 2 to 256 components, up to eight categorical variables and 256 total levels. Each table is limited to 256 MiB. Use at most 10 million coordinate entries and 10 million memberships. Cluster count must be between 2 and the smaller of 256 and the cell count. The iteration limit ranges from 1 to 100. The Java command also bounds work by `N*K*D*(250+40*I)+I*K*L^3 <= 40000000000`, using cells N, clusters K, components D, maximum iterations I and total levels L. For a larger fit use a suitable original runtime. Dividing a dataset into independent fits changes the model.

The Java fit uses ten k-means++ starts, at most 25 Lloyd steps, 20 shuffled update blocks and up to 20 clustering rounds per outer iteration. It uses a scalar width, fixed positive ridge penalties and the original default stopping tolerances. Different floating-point summation, tied distances and empty cluster handling can change initialization and later iterations. Degenerate configurations may fail explicitly.

## Repeat the comparisons

The verification script requires Python 3.11 and [harmonypy 0.0.10](https://pypi.org/project/harmonypy/0.0.10/) with numpy 1.26.4, pandas 2.2.3, scikit-learn 1.3.2 and scipy 1.11.4. Use a private environment if installation is allowed. Skip this external check and report it if those versions cannot be installed. The synthetic scale check uses the Python standard library.

Place the public [PC table](https://raw.githubusercontent.com/slowkow/harmonypy/19de40ddfb67d6733ea0ce969f0ede3e282198d8/data/pbmc_3500_pcs.tsv.gz) and [metadata](https://raw.githubusercontent.com/slowkow/harmonypy/19de40ddfb67d6733ea0ce969f0ede3e282198d8/data/pbmc_3500_meta.tsv.gz) in `references/` under their original names. The script checks both hashes, pairs the supplied rows by position and then shuffles metadata before the Java ID join. The tables come from a later repository snapshot. We fit new models with 0.0.10 on those inputs. This comparison does not use the later Harmony 2 output as the expected answer.

```sh
python tools/literature/harmony_fit/verify.py --java java --jar build/cli/omicsmatic-0.4.1.jar --reference references --report fits.json
python tools/literature/harmony_fit/check_scale.py --java java --jar build/cli/omicsmatic-0.4.1.jar --report scale.json
```

The [recorded comparisons](harmony-fit/RESULTS.json) cover three synthetic fits and two fits of the same 3,500-cell, 30-component PBMC input. The verifier compares every corrected coordinate, soft membership, iteration objective and zero-based cluster round. It allows a single cluster permutation per fit and records whether one was needed. It also checks stopping warnings and the absence of coordinate tables for invalid and missing input.

Both Java packages and harmonypy reached the 10-iteration cap on the PBMC data. With a limit of 30, all stopped at iteration 11. The largest absolute corrected-coordinate difference over the five checks was 1.13 × 10⁻¹¹. The unequal-group and two-covariate synthetic fits stopped on objective increases. Treat these as checks of upstream behavior and warning delivery.

The scale check uses 230,620 simulated cells in 35 groups with four dimensions and four clusters. It checks the row order, coordinate finiteness and membership sums. The size is motivated by [P005](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823418/). Neither this synthetic run nor the PBMC reference comparison is a reproduction of P005.

## Study scope

Harmony occurs in 32 papers in this catalog. [P015](https://pmc.ncbi.nlm.nih.gov/articles/PMC11735409/) and [R020](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) describe Python integration. [P123](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553293/) reports a Scanpy workflow. [P161](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447095/) reports the string `0.09`. [P170](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597823/) describes separate donor and batch effects with unit diversity penalties using Harmony 0.1.0. These reports motivate the supported operations. The reference checks apply to the tested Python edition and settings only.
