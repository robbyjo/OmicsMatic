# moscot temporal transport on prepared coordinates

[R020](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) describes transport between adjacent age groups. The [analysis scripts](https://github.com/theislab/neural_organoid_atlas/tree/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig1_HNOCA_establishment/pseudotime) prepare the maps and then subtract each input from its reverse projection. This command covers those two steps. It requires a prepared embedding and stops before the separate CellRank and diffusion pseudotime analyses.

## Install the historical solver privately

Use Python 3.11.8 and the [tested CPU dependencies](moscot/requirements.txt) in an isolated environment. Download and extract the [May 2023 source](https://codeload.github.com/theislab/moscot/zip/b1316bc47d52dcd14007f1ea718f8997fbb3f257). Supply the extracted `src/moscot` directory directly. The CLI checks all 65 package files and sets Flax's legacy FrozenDict option. The source archive used for the comparison had SHA-256 `111d284ea2b48e1bc3fed23794b3eb78b641ceea327884254c128de2aa7dbe6e`.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r docs/literature/moscot/requirements.txt
java -jar omicsmatic.jar moscot temporal --input prepared.h5ad \
  --python .venv/bin/python --source /path/to/src/moscot \
  --scores human --marginals script --out transport
```

On Windows use `.venv\Scripts\python.exe`. The article does not establish this exact software revision. This is a tested compatibility choice. At the later June revision ea7187e9db the solver name selected discrete transport in testing. Equal-sized groups concealed that mismatch. The CLI requires a neural output and checks its training diagnostics.

## Prepare and interpret the input

Supply unique cell IDs, finite floating point coordinates in `obsm["X_scpoli"]` and complete integer `obs["organoid_age_days"]` values from 1 through 450. Every right-closed interval ending at 15, 30, 60, 90, 120, 150 and 450 must be populated. The command rejects fractional ages, missing ages and unassigned cells. Record any filtering separately.

* `--scores human` calls the original scoring method using the expression and gene names in the AnnData object. Check the raw layer and reported missing genes. `--scores provided` uses existing finite `obs.prolif` and `obs.apoptosis` values.
* `--marginals script` follows the first script. It records exp(4 × (prolif − apoptosis)) but leaves the solver to prepare its default marginals. The source weights depend on the age gap. Target weights were uniform in the reference check.
* `--marginals formula` normalizes those exponential weights within each group and binds them on both sides. This is an explicit interpretation of the paper's formula. Report which choice you used.
* Training defaults to 25,000 iterations, 15,001 pretraining steps, batches of 1,024, validation every 250 steps, logging every 10 and patience 100. The second value comes from the pinned solver. Run `moscot --help` for overrides. The CPU timeout defaults to one day.

**Inspect warnings before interpretation.** On success, `cells.tsv` lists scores and nominal weights. `masses.tsv` records the actual prepared vectors keyed by age pair, side and cell. `training.tsv` contains each logged scalar with a zero-based index within its series. Inspect `temporal.log` for upstream warnings. `displacements.tsv` preserves input order. The second script evaluates **pull** on source coordinates and on the final target using the last map. These reverse differences alone cannot establish lineage or fate.

**SKIP3** means a prerequisite is missing or the environment needs the pinned dependencies. Restore the input or install the requirements. **FAIL2** means the input, source checksums, training or result checks failed. Read `analysis-status.json`, correct the cause and choose a fresh output directory. Failed and skipped runs retain diagnostics only.

## Compare against upstream

Download the [published vocabulary](https://raw.githubusercontent.com/theislab/neural_organoid_atlas/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/supplemental_files/scpoli_model_params/var_names.csv). The [verifier](moscot/verify.py) generates synthetic expression and coordinates for 133 rows in seven unequal groups. It checks both marginal choices, the scores, every effective mass, training statistics, terminal handling, all four displacement coordinates, a missing input and an invalid age. It uses six training steps and four pretraining steps for speed. This validates the command against direct calls. The original training input and published biological results were not reproduced.

```sh
.venv/bin/python -I -B docs/literature/moscot/verify.py --java /path/to/java \
  --jar omicsmatic.jar --source /path/to/src/moscot --genes var_names.csv --out check.json
```
