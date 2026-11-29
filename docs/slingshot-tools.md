# Slingshot lineage and pseudotime workflows

`slingshot-tools` runs unchanged Slingshot 2.10.0, TrajectoryUtils 1.10.1 and
princurve 2.1.6 in a qualified private Linux runtime. Java verifies complete
cluster geometry, initial lineage weights, final pseudotime assignments and
the original convergence rule. Graph construction and principal-curve fitting
remain upstream operations.

```text
java -jar omicsmatic-0.4.1.jar slingshot-tools --export-setup NEW_SETUP
java -jar omicsmatic-0.4.1.jar slingshot-tools --request REQUEST.json --out NEW_ANALYSIS
java -jar omicsmatic-0.4.1.jar slingshot-tools --verify SAVED_BUNDLE --scratch NEW_VERIFICATION
```

**Missing, forbidden or unqualified prerequisites produce SKIP3 / exit 3. The
dependent analysis is skipped.** Read the exported `SETUP.md`. Prepare the exact
permitted private profile, warm graphics caches before its first binding, then
use `bind_runtime.py` with a NEW output. Install only where permitted; otherwise
ask the administrator to prepare the profile and skip the analysis meanwhile.
The analysis command never installs packages or changes an existing runtime.
Version labels alone do not establish qualification.

The input is a trusted local RDS list with exactly `embedding` and `clusters`:

```r
saveRDS(list(embedding = complete_embedding,
             clusters = complete_aligned_cluster_labels), "whole-input.rds")
```

The embedding is a finite cell-by-dimension numeric matrix. Clusters are aligned
character, numeric or factor hard labels, or a finite nonnegative cell-by-cluster
weight matrix. Keep all original cells and columns. Completely anonymous axes
may receive names from the original source. Supplied missing, empty, duplicate
or misaligned names and missing labels are refused. No expression normalization,
embedding inference, external population filtering or author settings are inferred.

Use the exported `request-example.json`. Its absolute Linux input/runtime paths,
root/end cluster lists, distance/outgroup settings, seed, maximum iterations,
threshold and process/numeric/computation capacities must be explicit. Empty root
and endpoint lists select the original automatic behavior. The original defaults
include `omega_scale=1.5`, `maximum_iterations=15` and `threshold=0.001`.
Other curve settings retain their original defaults, including internal
`approx_points` behavior; this does not discard input cells. MNN and median-center
modes require separate qualification.

**Invalid data, capacity, numerical/integrity failure or unproven convergence
produce FAIL2 / exit 2. No complete requested result is admitted.** Read
`WARNINGS.md`, `FAILURE.json`, `bundle/SOURCE-FAILURE.json`, all original-stage
diagnostics, `bundle/source/convergence.json` and process stderr. Preserve the
whole input, private runtime, actual producing JAR at its producing path and every
partial or failed object. Diagnose before a NEW output. Do not patch upstream
source, truncate input populations, repair identifiers/nonfinite inputs, change
settings silently or refresh saved identities.

Slingshot can return a model after exhausting its iteration limit without a
convergence warning. This workflow keeps that original result and separately
replays complete original prefixes to establish its exact stopping rule. It also
replays every default `smooth.spline` call using its previous internal curve
weights. If the original default spline needs its silent `spar=1` fallback, or
convergence remains unproven, completion is withheld. The primary fit settings
are never automatically changed. Replay cost grows quadratically with the
declared iteration limit; capacities can therefore refuse a complete analysis.

**Zero total lineage weight is a numerical refusal.** In the retained 140-row
control with three explicitly unclustered observations, the original expression
`sum(W / rowSums(W))` was NaN and all 280 global ranks were NaN, although the
original function returned finite pseudotimes. That original result is retained
as unreportable. The adapter checks the initial and every replayed iteration's
global rank normalizer and returns FAIL2 for this condition. Read `rank-initial.json`,
`rank-iteration-*.json` and any `*-UNREPORTABLE.rds`. Verify authoritative cluster
assignments or qualify an upstream method supporting the complete population.
Keep all rows; do not invent labels or remove cells to obtain a pass.

Several source behaviors affect interpretation:

- MST mean centers normalize cluster weights within each assigned cell. Curve
  initialization uses raw column weights. These centers can differ for soft
  assignments with unequal row sums.
- The original automatic distance selector uses frequencies of matrix element
  values from `table(clusters)`, rather than per-cluster cell counts. Java checks
  the resulting explicit simple, diagonal or full-covariance geometry. Full
  covariance verification requires reciprocal 1-norm condition at least `1e-10`;
  there is no ridge or pseudo-inverse substitution.
- The original positive-distance floor is retained. Structural infinite graph-edge
  confidence remains explicit source metadata. Java does not independently
  reconstruct the minimum spanning tree or refit its spline/principal curves.
- Initial lineage weights overlap and need not sum to one. Complete unclustered
  rows are retained and a nonfinite global rank normalizer withholds curve fitting.
  Final default pseudotime is missing exactly
  when the corresponding curve weight is zero; the original unmasked lambda is
  retained separately. There is no pseudotime imputation.
- Original weight updates use NA masks and explicitly assign masked NaN weights
  to one and NA weights to zero before clipping and reassignment. These are the
  unchanged original algorithm's rules; they do not permit nonfinite inputs or
  arbitrary nonfinite final outputs.

Saved verification works on Windows and Linux with the identical retained
producing JAR. It rechecks captured bytes and complete native arithmetic without
rerunning R. It does not independently parse the input RDS, compare plot pixels
or authenticate execution history.

The paper audit covers Slingshot uses in P008, P015, P073 and recovered P165.
Only P073 explicitly reports version 2.10.0. Other versions, representations and
complete commands are unreported. Separate tradeSeq tests, SpaceFlow, dynamic
expression models and Azimuth reference annotation are outside this workflow.
Seven source-use reviews include three positive Azimuth uses; Azimuth remains
pending. P018's lowercase “azimuth” is an angular coordinate, and its false
software observation is explicitly archived and retired at catalog admission.
No whole-paper reproduction or biological accuracy is certified.

See the [source review](literature/slingshot-reviewed-source-audit/ROLES.json),
packaged `SOURCE.json`, complete original source archives and `LICENSE-*` notices.
Slingshot is Artistic-2.0, TrajectoryUtils GPL-3, princurve GPL-2, and the two matrix
dependencies MIT. Java geometry follows GPL-3 TrajectoryUtils; the original
curve runtime remains separate.
