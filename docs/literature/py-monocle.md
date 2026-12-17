# py-monocle pseudotime for P024

Use `py-monocle search` to order cells on a prepared two-dimensional microglia UMAP and select the root with the highest signed Pearson correlation between pseudotime and observed Braak stage. **The maximum uses the same observations for root selection and evaluation. It is optimistic as an estimate of predictive performance.** Keep cell identifiers and per-cell results private.

## Choose a profile explicitly

Both profiles require Braak stage 0, CERAD 1, dementia 0 and MCI 0 for candidate roots. The profiles differ in ways that change the result.

| Profile | Candidate restrictions | Default cap |
| --- | --- | ---: |
| `paper` | Criteria described in the [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/). | 200 |
| `notebook` | The released [analysis class](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory/analysis.py) also requires age ≤70, UMAP 1 >19 and UMAP 2 >1. These coordinates depend on orientation and scale. | 20 |

The [figure notebook](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory/generate_figures.ipynb) calls the class with 20 trials for speed. The class itself defaults to 500. Set `--trials 500` with the notebook profile to use that cap. Like the class, both profiles sample without replacement if more candidates are available than requested, otherwise use every candidate in input order. The comparison uses seed 42 for the NumPy draw. The authors' draw state was unavailable.

## Private runtime

**Review [BioTuring's noncommercial terms](https://github.com/bioturing/py-monocle/blob/a0d77b63309af6939cb0a8799471e543fa328ac8/LICENSE) before use.** The package requires separate commercial authorization. No BioTuring implementation is bundled. If unavailable or installation is prohibited, skip this operation.

Obtain the unmodified [py_monocle directory](https://github.com/bioturing/py-monocle/tree/a0d77b63309af6939cb0a8799471e543fa328ac8/py_monocle) from commit `a0d77b63309af6939cb0a8799471e543fa328ac8` with original bytes. Supply the directory containing `__init__.py` as PACKAGE. The CLI checks all seven source hashes before importing the package. The article does not pin an exact revision. This comparison uses 0.1.1 with Python 3.11.8 on Windows.

Create a separate environment and replace PYTHON with its interpreter path. Use JAVA to identify the JDK executable and JAR to identify the OmicsMatic executable.

```text
python -m venv env
PYTHON -m pip install -r docs/literature/py-monocle/requirements.txt
JAVA -jar JAR py-monocle search --input Microglia_umap.h5ad --profile notebook --python PYTHON --package PACKAGE --out notebook-run
JAVA -jar JAR py-monocle search --input Microglia_umap.h5ad --profile paper --python PYTHON --package PACKAGE --out paper-run
```

The input H5AD must be restricted to the intended cell subset before use. Provide unique cell names, two finite floating-point coordinates in `obsm["X_umap"]` and numeric `obs` columns named `Braak`, `CERAD`, `dementia`, `MCI` and, for the notebook profile, `age`. Use stages 0 to 6. As in the released analysis, only values greater than −1 enter the correlation. Missing stage values and negative sentinel codes ≤−1 are excluded from scoring. Those cells remain part of the graph. The workflow does not compute UMAP, run Palantir or train the paper's disease models.

## Graphs, output and warnings

The package sets a fixed centroid initialization seed. Default `--graph reuse` fits one graph, constructs the projected graph once and uses the original ordering routine separately for each root. `--graph refit` repeats the full graph construction at each trial as in the deposited script. The fit uses the library defaults with no cluster labels. Adjust `--seed` for a different root draw and `--timeout-seconds` for the worker time limit, which defaults to 14,400 seconds.

- `trials.tsv` contains one-based trial numbers, zero-based input row indices, root IDs and correlations. The first maximum wins a tie. Different input roots can map to the same principal node.
- `selection.tsv` records the chosen root and correlation, number of scored cells, eligible roots and exact ties. `pseudotime.tsv` retains all cells in input order with their stage inclusion flags.
- **SKIP3** means an input or runtime is missing. Check the path, dependency pins and terms. Install only where allowed.
- **FAIL2** means the analysis failed. Check the metadata, available roots, UMAP format, package hashes and time limit. Undefined correlations and disconnected or nonfinite times stop the run. Correct the issue before rerunning in a fresh directory.
- For exit 0, review `WARNINGS.md` and the trial distribution. A selected correlation from these data does not validate a clinical prediction model.

## Numerical comparison

Use the [published microglia H5AD](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory/processed_data/model_output/Microglia_umap.h5ad) from the same study revision. Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and NUMBA_NUM_THREADS to 1 for the comparator.

```text
PYTHON -I -B docs/literature/py-monocle/verify.py --java JAVA --jar JAR --input Microglia_umap.h5ad --package PACKAGE --out comparison.json
```

The verifier runs 20 independent reference fits for the notebook choices and checks the complete winning pseudotime vector, cell order, trial indices and correlations. It checks the 200 paper draws on a separate fitted graph by resolving the root nodes and computing paths for each distinct source. It also tests per-trial refitting on synthetic coordinates and verifies missing-runtime and invalid-profile exits. The seed and library choice make this a check of the published method. Exact recovery of the authors' random draws is unverified.

## Results on the public embedding

Both profiles used 107,165 cells. The correlation calculation included 106,736 cells with observed stage values. The same 429 cells lacking a stage remained in the graph. The comparison uses root seed 42 with the pinned package and numerical dependencies above.

| Profile | Eligible roots | Trials | First winning trial | Trials tied for maximum | Pearson r range |
| --- | ---: | ---: | ---: | ---: | ---: |
| Paper | 3,159 | 200 | 7 | 15 | −0.253423 to 0.186146 |
| Notebook | 268 | 20 | 3 | 5 | 0.173037 to 0.183313 |

The 200 sampled roots mapped to 42 distinct starting nodes. Repeated projections explain why different roots can yield identical scores. All trial correlations and selected times matched the independent calculations in the verifier. The saved notebook log reports a maximum of 0.181 at three decimal places. Keep that published value separate from these seeded comparisons. The profiles change the candidate pool and the number of trials simultaneously, so the change in maximum cannot be attributed to either choice alone.
