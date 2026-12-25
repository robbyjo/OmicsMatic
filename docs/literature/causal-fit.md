# Fit LIANA+ causal networks

[R046, Oliver et al.](https://doi.org/10.1038/s41586-024-07571-1) used repeated mixed-integer fits to select signed paths. The [released notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/3.CausalPaths.ipynb#L446-L461) used Gurobi. Start with the full signed interaction network. Java can select the reported factors, check which measured nodes survive directed pruning and calculate cell-type weights. Fitting is a separate command with an explicit solver choice.

**Original R046 fits remain skipped.** The [released analysis](https://github.com/Teichlab/PanGIAtlas/tree/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B) supplies the prior and printed scores. We could not locate the exact sampled expression matrix, full weights or 100 fitted tables. Check `WARNINGS.md` and `measurements.tsv` even when preparation succeeds.

## Check saved fits in Java

**Use the full `fits.tsv` before plotting or combining seeds.** If you have a
saved export, you can check its selected signals without installing Python,
LIANA+ or a solver. Recheck older runs that lack `signal-layers.tsv`.

```sh
java -jar omicsmatic.jar causal-fit layers --fits fitted/fits.tsv --out checked
```

Keep the original tab-separated headers. The command reads `seed`, `source`,
`target`, `source_pred_val`, `target_pred_val`, `edge_type` and `edge_pred_val`.
Include all 100 consecutive seed blocks from 0 through 99. Keep internal
links, the empty source on the incoming boundary and any empty target on
the outgoing boundary. A plot, filtered network or occurrence table has
already lost information needed for this check.

For each seed, Java checks that a directed link is selected at most once,
that each node has a consistent signed state and that an active node has
an incoming signal of its sign. A selected internal link carries the source
state times its interaction sign. A target can receive signals of both signs.
The interaction sign for a given ordered pair must agree across fits. A node
cannot be both a perturbation target and a measured output.

The [pinned CORNETO model](https://github.com/saezlab/corneto/blob/816423f166089b8fe2931d15724301a06af4c945/corneto/methods/signflow.py#L178-L236)
requires every selected internal signal to advance at least one layer,
including inhibitory links. The Java check removes vertices with no remaining
predecessor and propagates the largest predecessor depth plus one. If vertices
remain, the selected signals contain a directed cycle. A cycle in the original
prior, in flows that carry no signal or in a union of different fits is allowed.

Both `layers` and new `run` analyses write `signal-layers.tsv` and set
`signal_layers_verified` on success. Each row represents one named endpoint
of a selected signal in one seed. The output uses first appearance order.

| Column | Meaning |
| --- | --- |
| `seed`, `node` | Fit index and original identifier. |
| `state` | Signed node state rounded to −1, 0 or 1 after the residual checks. |
| `layer` | Longest selected path ending here, in links. A root has depth zero. |
| `incoming`, `outgoing` | Selected links with two named endpoints. Open boundaries add no depth or degree. |
| `artificial` | True for the model's internal source, perturbation, measurement and sink nodes. |

The depths describe one possible ordering. Avoid interpreting them as time,
as the continuous values assigned by a particular solver or as biological
evidence. An absent row may indicate a node with no selected link. The saved
export check cannot detect every missing edge or verify private flow values,
the original prior, scores, costs or solver optimality. It reports this limit in
`WARNINGS.md`.

**FAIL2** means the export failed validation. Check the indicated seed against
the unfiltered table and the pinned solver profile. Correct the source and
rerun in a fresh directory. No partial layer table is released. **SKIP3**
means a required file is missing. Restore the file and retry.

For a full `run`, Java also checks each private flow against its independent
[0 to 10 variable bounds](https://github.com/saezlab/corneto/blob/816423f166089b8fe2931d15724301a06af4c945/corneto/backend/_base.py#L575-L585)
and its indicator bounds. Both use a residual tolerance of `1e-5`. Only a
successful full replay sets `flow_bounds_verified`. Rerun with matched inputs
if an earlier run lacks this evidence.

## Before using a solver result

**FAIL2 means the run produced no usable tables.** Resolve contradictory signs for a directed pair in your source, keeping an audit of the decision. The direct run rejects self-links, repeated directed pairs and competing signs before it starts a solver. The reverse direction is a separate pair. Never choose a sign just because it occurs first.

The Python helper checks CVXPY's reported solver and optimal status during each fit. Before releasing any tables, Java also checks the runtime package versions, the selected solver and all 100 ordered objective rows. For each seed the reported total must match `loss + 0.2 × edge + node + noise` within `1e-10 + 1e-12 × max(abs(total), abs(recomputed))`. All 100 seeds must have fitted rows. A mismatch means you should check the pinned versions, solver selection and objective weights, then retry in a new directory. A successful run records `solver_and_objectives_verified`, `signal_noise_replayed` and `objective_components_replayed` in the analysis metadata.

**Rerun earlier fits if the output lacks `objective-checks.tsv`.** A correct total can hide equal and opposite errors in two terms. For every seed Java now recomputes each term from the original score tables, weights and private solver arrays. Compare each `replayed_*` field with its counterpart in `objectives.tsv`. Each comparison uses the same absolute and relative tolerance as the total.

| Component | Independent calculation |
| --- | --- |
| Loss | For each measured score `s` and signed state `z`, add `abs(s) − s × z`. The state is activation minus inhibition. |
| Edge | Sum positive flow indicators, including flows without signals. Multiply by 0.2 only in the total. |
| Node | For each unmeasured intermediate, add a uniform draw between 0.005 and 0.01 to its base cost. Multiply by activation plus inhibition. The base is 10 for a missing weight, 1 below 0.1 and 0.1 otherwise. |
| Noise | Sum the seeded coefficients times activation plus inhibition on every augmented edge. |

Java checks the directed graph against the input, including the retained vertices, signed interactions, artificial endpoints and measurement order. It requires balanced flow and checks that every reported signal has flow. It also matches each exported endpoint, role, score and signed state to its expected position. The [pinned CORNETO constraints](https://github.com/saezlab/corneto/blob/816423f166089b8fe2931d15724301a06af4c945/corneto/methods/signflow.py#L217-L314) allow a positive flow indicator on an edge without a transmitted signal.

For this profile, [LIANA+ 1.0.4](https://github.com/scverse/liana/blob/1543d165a7d6b682f8b2b2557216089a75450c98/liana/method/fun/_causalnet.py#L174-L190) draws one value per unmeasured vertex before drawing positive coefficients between 0.01 and 0.02 in the solver's augmented edge order. Java repeats that sequence with NumPy-compatible PCG64 for each seed. It multiplies each coefficient by the sum of the original activation and inhibition values. It keeps solver residuals in the sum, including on edges omitted from the exported table. The raw arrays stay in temporary private storage. Java requires each binary variable within 0.00001 of zero or one and compares the perturbation to the replay with tolerance `1e-10 + 1e-12 × abs(replay)`.

[CORNETO](https://github.com/saezlab/corneto/blob/816423f166089b8fe2931d15724301a06af4c945/corneto/methods/carnival.py#L158-L201) exports the activation minus inhibition difference when its magnitude exceeds 0.5. Java verifies these values in order, including artificial endpoints. Ordinary signals must agree with the edge sign and the source state. A target can have a different state. [The flow constraint](https://github.com/saezlab/corneto/blob/816423f166089b8fe2931d15724301a06af4c945/corneto/methods/signflow.py#L226-L254) allows active flows with no signal. Do not substitute the row count in `fits.tsv` for the edge term of the objective. A replay checks the solved values and exported states. It cannot establish optimality independently of the solver or reconstruct the original study.

These checks establish consistency of the returned data. The open-source comparison uses synthetic inputs and SciPy. License eligibility and the original study's Gurobi fits remain unverified.

## Prepare the R046 monocyte graph in Java

Download the pinned [ppis.csv](https://raw.githubusercontent.com/Teichlab/PanGIAtlas/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/data/ppis.csv). Verify SHA-256 `73e89d024034d8bab3ec7a6f58f6bc290c11f63d5b50d9122dcbe41e20abe16c`. The [study helper](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/scripts/utils.py) reads the CSV when present. A fresh OmniPath query can return different interactions.

```sh
java -jar omicsmatic.jar causal-fit prepare --profile r046 --network ppis.csv --out prior
```

The profile sorts the prior by source, target and sign. It appends positive TFF2 and TFF3 links to CXCR4, in that order, then removes duplicates. Only TFF3 is measured as an input, with score +1. The default 11 output scores come from notebook cell 20 at the printed precision.

To repeat factor selection, add `--activities acts_df.csv` with columns `cell_type,tf,activity,fdr`. Keep Monocyte rows with FDR ≤ 0.05 and a case-sensitive match for STAT, NFKB or REL anywhere in the factor name. If multiple selected rows share a name, the last score wins, with a warning. The separate [sampling notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/2.CCC.ipynb) describes the sampled cells. Verify the exact subset before using files from the [atlas collection](https://www.gutcellatlas.org/pangi.html).

| Published step | Java check |
|---|---|
| Sorted protein links and added ligand links | 8,931 rows + 2 additions − 54 repeats = 8,879 signed links among 4,026 nodes |
| Reachability | 2,082 nodes forward from TFF3 and 1,572 in reverse from the ten present outputs |
| Intersection | 746 nodes and 3,103 directed links. NFKB is absent. NFKB2 and REL are unreachable. Eight outputs survive. |
| Saved plot | All 39 original displayed links occur in the retained graph. The notebook appends the TFF2 copy after fitting. |

Use `network.tsv` for fitting. It preserves the full ordered prior because the upstream graph builder uses the original vertex order for seeded perturbations. Rebuilding it from `retained.tsv` can change that order. The retained table is for inspection. The command follows directed paths through measured outputs and retains cycles. It records input and output omissions in `measurements.tsv`. See `nodes.tsv` for both reachability flags, membership and base penalties before random noise.

## Prepare other networks and weights

```sh
java -jar omicsmatic.jar causal-fit prepare --profile network --network links.tsv --inputs in.tsv --outputs out.tsv --weights weights.tsv --out prior-custom
```

This profile preserves supplied link order and uses the score tables below. Neither study ligands nor printed factors are inserted. Both profiles accept TSV or CSV with headers, including a leading unnamed pandas index and optional gzip compression. Self-links and duplicate signed rows are reported and removed. Resolve conflicting signs for one directed pair before fitting. CORNETO can collapse the pair to one edge. A graph without a directed input-to-output path fails.

Choose one weight source during preparation.

* Pass `--weights weights.tsv` for existing fractions.
* Pass `--expression expression.mtx --genes genes.tsv --cells cells.tsv` for a sparse **genes by cells** Matrix Market file. Use general coordinate format with real or integer entries, one-based indices and annotations in matching order. Give genes a `node` column and cells unique `cell` IDs and a `cell_type` column. For the network profile specify `--target`. R046 requires Monocyte. Like the notebook’s sparse `getnnz`, Java counts stored entries per gene in selected cells, including explicit zeros, and divides by the number of selected cells. Ensure one stored entry per coordinate unless repeats are intentional. Counts above the selected cell count fail.
* Omit both for graph inspection only. **No weights are fabricated.** Recover matched inputs before fitting. In a supplied weight table, unlisted intermediate nodes receive the upstream missing penalty of 10. This differs from an observed fraction of zero.

With weights present, supply the resulting `network.tsv`, `inputs.tsv`, `outputs.tsv` and `weights.tsv` to `causal-fit run`. A missing file returns 3. Restore it and retry. Invalid scores, headers or matrix dimensions return 2. Correct the data and use a fresh output directory. Neither failure publishes partial analysis tables.

## Solver choice and licensing

**Supply your own licensed Gurobi installation.** For `--solver gurobi`, install the adapter's pinned gurobipy 11.0.3 in your private environment under your own agreement. Set `GRB_LICENSE_FILE` to an absolute path to your readable, valid license. Keep that file out of repositories, scripts and result folders. The project provides no license, tokens or Gurobi software. The Gurobi branch requests MIPGap 0 and IntegralityFocus 1. It remains **unverified**. We checked the missing-license path without installing or invoking Gurobi.

**SKIP3** means a prerequisite is absent. Check the input paths, Python packages and selected solver. If a license is needed, confirm eligibility, license validity and model size with your administrator. Leave that run skipped if you cannot meet the requirements. There is no automatic fallback.

For an independent **SciPy HiGHS** analysis select `--solver scipy`. This uses a zero relative MIP gap. It has no equivalent of the notebook’s IntegralityFocus setting. Solver tie-breaking and numerical tolerances can change selected edges. Compare frequencies only within a declared solver profile.

## Run

Create an isolated CPython 3.11 environment and install the [pinned open-source dependencies](causal-fit/requirements.txt) with that interpreter. The tested environment uses Python 3.11.8 on Windows. The environment file lists Python 3.8.18. The notebook output shows CVXPY 1.4.1, whereas the environment files specify 1.3.1. The Gurobi release used in the original run remains unconfirmed. The command checks LIANA+ 1.0.4, CORNETO 0.9.1a5, CVXPY 1.3.1, NumPy 1.24.4, pandas 2.0.3 and SciPy 1.10.1.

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
- `objectives.tsv` records optimal status, verified solver name, total, loss, active flow indicator count, node cost and perturbation term. CVXPY supplies the weighted total. The adapter observes solver status without changing the optimization.
- `signal-checks.tsv` records the number of unmeasured vertices, augmented edges, exported signals, active flow indicators and replayed perturbation per seed. Review the [reference check](causal-fit/SIGNALS.json).
- `objective-checks.tsv` includes all four reconstructed terms, the weighted total and counts of active intermediates, flows without a signal and exported signals. The [two synthetic comparisons](causal-fit/REPLAY.json) show how these counts can differ.
- `runtime.tsv` lists versions. Inspect `manifest.yaml`, `analysis-status.json` and `WARNINGS.md`. The helper discards raw solver streams to avoid logging private license details.

**FAIL2** means the run failed. Correct invalid input or unreachable measured nodes, check solver limits, or increase the whole-run timeout (default 3,600 seconds). A failed or skipped run publishes diagnostics only. Retry in a fresh directory.

## Reproduce the open-source check

```sh
python docs/literature/causal-fit/verify.py --python /path/to/python --java /path/to/java --jar omicsmatic.jar --out check.json
```

The verifier compares 100 fits on an eight-link synthetic graph against direct LIANA+ calls. It checks the recorded solver, every row, all four objective components per seed, weighted totals, the 100 independently replayed edge perturbations, branch frequencies and the missing-license exit. The synthetic input includes a sparse matrix with four stored zeros in the selected cells. On a second, three-link graph, [a separate calculation](causal-fit/exhaustive.py) enumerates the three possible optimal branch selections using NumPy draws. It checks the chosen edges, signs, fitted states, all four costs and weighted totals for another 100 seeds. This example includes a measured output with a nonzero loss in some fits. The solver comparison establishes no agreement with Gurobi or the original study fits.

Use the pinned Python interpreter with public network access for the independent R046 check.

```sh
/path/to/python -B docs/literature/causal-fit/verify_atlas.py --java /path/to/java --jar omicsmatic.jar --out atlas-check.json
```

The verifier checks three pinned file hashes and parses the saved notebook without executing its cells. It compares every signed link and node, checks order against [LIANA+](https://pypi.org/project/liana/1.0.4/) and [CORNETO](https://pypi.org/project/corneto/0.9.1a5/) with Python hash seed zero, tests the penalties with synthetic weights and compares all five printed rows through the CORNETO study display. It cannot recover unprinted frequencies. Original hash seed, solver choices and ordering across environments remain potential sources of differences.

### Verify the layer checks

Use the same pinned open-source environment as above. The
[layer verifier](causal-fit/verify_layers.py) also runs the direct and exhaustive
comparisons described above.

```sh
/path/to/python -s -B docs/literature/causal-fit/verify_layers.py \
  --java /path/to/java --jar omicsmatic.jar --out layers.json
```

Across three synthetic networks, NetworkX independently confirmed the layer,
state and degree checks on 2,051 node rows from 300 fits. The two Java entry
points produced byte-identical layer tables for each network. An inserted
cycle in seed 99 caused exit 2 and left only diagnostics.

A second control fixes the return flow at 0.002. The upstream model rejects
the selected feedback cycle under its default layer constraint. It accepts
the same signals when that constraint is disabled for the control, and accepts
the same flow without the return signal under the default constraint. See the
[comparison results](causal-fit/LAYERS.json) for the three solver outcomes,
software versions and study-data limits.
