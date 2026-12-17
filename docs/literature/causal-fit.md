# Fit LIANA+ causal networks

[R046, Oliver et al.](https://doi.org/10.1038/s41586-024-07571-1) used repeated mixed-integer fits to select signed paths. The [released notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/3.CausalPaths.ipynb#L446-L461) used Gurobi. This command starts with a prepared signed graph, signed input and output scores, and node weights. It covers model fitting. Defining the graph, selecting factors, preparing cell-type scores and interpreting the results remain separate study steps.

## Solver choice and licensing

**Supply your own licensed Gurobi installation.** For `--solver gurobi`, install the study's gurobipy 11.0.3 in your private environment under your own agreement. Set `GRB_LICENSE_FILE` to an absolute path to your readable, valid license. Keep that file out of repositories, scripts and result folders. The project provides no license, tokens or Gurobi software. The Gurobi branch requests MIPGap 0 and IntegralityFocus 1. It remains **unverified**. We checked the missing-license path without installing or invoking Gurobi.

**SKIP3** means a prerequisite is absent. Check the input paths, Python packages and selected solver. If a license is needed, confirm eligibility, license validity and model size with your administrator. Leave that run skipped if you cannot meet the requirements. There is no automatic fallback.

For an independent **SciPy HiGHS** analysis select `--solver scipy`. This uses a zero relative MIP gap. It has no equivalent of the notebook’s IntegralityFocus setting. Solver tie-breaking and numerical tolerances can change selected edges. Compare frequencies only within a declared solver profile.

## Run

Create an isolated CPython 3.11 environment and install the [pinned open-source dependencies](causal-fit/requirements.txt) with that interpreter. The tested environment uses Python 3.11.8 on Windows. The notebook environment listed Python 3.8.18. The command checks LIANA+ 1.0.4, CORNETO 0.9.1a5, CVXPY 1.3.1, NumPy 1.24.4, pandas 2.0.3 and SciPy 1.10.1.

Use tab-separated files with a header. Node identifiers must be plain text. Leading underscores and missing-value codes are reserved. The downstream study display excludes any edge whose endpoint contains an underscore.

| File | Required columns | Checks |
| --- | --- | --- |
| network | source, mor, target | Distinct directed signed links. Use +1 or −1. Exclude self-links. |
| inputs and outputs | node, score | One finite nonzero score per node. The two sets must be disjoint. Every measured node must survive directed reachability pruning. |
| weights | node, weight | One fraction in [0,1] per listed node. Unlisted intermediates receive the upstream missing penalty of 10. |

```sh
/path/to/python -m pip install -r docs/literature/causal-fit/requirements.txt
java -jar omicsmatic.jar causal-fit run --python /path/to/python --solver scipy --network network.tsv --inputs in.tsv --outputs out.tsv --weights weights.tsv --out fitted
java -jar omicsmatic.jar corneto graph --input fitted/fits.tsv --profile seeds --out display
```

LIANA+ builds the prior graph and fits seeds 0 through 99. The node cutoff is 0.1, with penalties 1 below and 0.1 at or above the cutoff. Measured nodes have zero node penalty. The edge penalty is 0.2. LIANA+ adds seeded perturbations. Keep row order fixed to reproduce the mapping of draws to graph elements. The interpreter uses a fixed hash seed.

- `fits.tsv` preserves the upstream edges, internal rows and seed. See [CORNETO](corneto.md) before using the study-specific display rules, including the TFF3-to-TFF2 copies.
- `objectives.tsv` records optimal status, verified solver name, total, loss, edge count, node cost and perturbation term. CVXPY supplies the weighted total. The adapter observes solver status without changing the optimization.
- `runtime.tsv` lists versions. Inspect `manifest.yaml`, `analysis-status.json` and `WARNINGS.md`. The helper discards raw solver streams to avoid logging private license details.

**FAIL2** means the run failed. Correct invalid input or unreachable measured nodes, check solver limits, or increase the whole-run timeout (default 3,600 seconds). A failed or skipped run publishes diagnostics only. Retry in a fresh directory.

## Reproduce the open-source check

```sh
python docs/literature/causal-fit/verify.py --python /path/to/python --java /path/to/java --jar omicsmatic.jar --out check.json
```

The verifier compares 100 fits on an eight-link synthetic graph against direct LIANA+ calls. It checks the recorded solver, every row, all four objective components per seed, weighted totals, branch frequencies and the missing-license exit. The study inputs were unavailable. This comparison establishes no agreement with Gurobi or biological result.
