# Slingshot setup and required actions

The adapter runs unchanged Slingshot 2.10.0, TrajectoryUtils 1.10.1 and
princurve 2.1.6 under the explicit R 4.3.3 profile in `LOCK.json`.
Only P073 explicitly reports Slingshot 2.10.0. Other reviewed papers do not
establish their exact edition, embedding, complete command or environment.
This workflow does not claim to reproduce those papers or tradeSeq tests.

**Missing, forbidden or unqualified prerequisites: SKIP3 / exit 3. The dependent
analysis is skipped.** Export this setup to a new directory. Use an existing
permitted Linux x86_64 micromamba executable to prepare a NEW private prefix:

```text
python3 prepare_runtime.py --manager /absolute/micromamba --prefix /absolute/NEW-runtime --build-root /absolute/NEW-build --out /absolute/NEW-install-record --install
python3 bind_runtime.py LOCK.json 2.10.0 /absolute/NEW-runtime /absolute/NEW-runtime/bin/Rscript /absolute/NEW-binding
```

`prepare_runtime.py` downloads the explicit original dependency packages and
installs all five bundled, unchanged source archives. It requires permission to
install and network access for missing cached dependencies; use it only where
the operating environment permits. It never changes system R/Python or an
existing prefix. If installation is unavailable, retain the SKIP3 record and skip
the analysis; ask the system administrator to prepare the stated profile. The
adapter itself never installs packages. A matching version alone is insufficient:
binding checks the complete package profile, original 157 definitions, complete
private runtime payload and loaded host files.

The installer warms original PNG/PDF graphics and font caches while the NEW
runtime is still unbound. First-use font caches would otherwise change a cold
runtime during its graphics probe. Never warm or install into a bound scientific
runtime. If preparing a permitted prefix manually, run `graphics_prepare.R` there
before its first binding, retain that preparation record, and then bind a NEW
output. A changed bound payload is refused; old saved identities are not refreshed.

TrajectoryUtils calls DelayedMatrixStats during cluster geometry; imports of
Slingshot alone do not establish readiness. This profile includes unchanged
DelayedMatrixStats 1.24.0 and sparseMatrixStats 1.14.0. A prior development
runtime lacked them and its complete failed attempt is retained separately.

The trusted local RDS input must be a list with exactly `embedding` and `clusters`
in that order. `embedding` is the complete finite cell-by-dimension numeric matrix;
`clusters` is an aligned hard-label vector or finite nonnegative cell-by-cluster
weight matrix. No counts normalization, embedding inference or external
cell/feature selection occurs. The original source may name entirely anonymous
axes; partial empty names, duplicates, missing labels and misaligned supplied
names are refused. Keep original inputs. Use `request-example.json` with explicit
absolute Linux paths, roots/endpoints, distance/outgroup settings and capacities.

Mean centers and explicit simple/full/diagonal distances are qualified; MNN and
median-center modes require separate validation. Java full covariance verification
requires reciprocal 1-norm condition at least `1e-10`; no ridge or pseudo-inverse
is substituted. The original automatic distance selector uses frequencies of
matrix element values, not cluster sizes. The original positive-distance floor,
unclustered rows, overlapping lineage weights and structural missing pseudotimes
remain explicit. Zero total lineage weight makes the original global rank
normalizer nonfinite; the adapter retains the whole input/lineages and returns
FAIL2. Read `rank-initial.json`, `rank-iteration-*.json` and any raw
`*-UNREPORTABLE.rds`. Verify authoritative cluster assignments or qualify an
upstream method supporting the complete population. Do not remove cells or invent
labels to pass. Ordinary per-lineage pseudotime NA with positive total row weight
is retained. The original default internal curve approximation retains all
input cells.

Original weight updates use NA masks and explicitly assign masked NaN weights
to one and NA weights to zero before clipping and reassignment. These are
unchanged original algorithm rules. They do not admit nonfinite inputs or
arbitrary nonfinite final results; default pseudotime NA is a separate typed mask.

**Invalid data, capacity, numerical/integrity failures or unproven convergence:
FAIL2 / exit 2. No complete requested result is admitted.** Slingshot may stop at
its iteration limit without warning. Separate complete original prefix calls
check its exact stopping rule; they do not change the primary model. Every
default spline call is replayed with its exact prior internal weights to detect
whether the original silent `spar=1` fallback would be needed. Any needed fallback
withholds completion. Convergence replay costs grow quadratically with the
declared limit and can exceed capacities. No automatic iteration increase occurs.

Read `WARNINGS.md`, `FAILURE.json`, `bundle/SOURCE-FAILURE.json`, the complete
`bundle/source/*-diagnostics.json`, `bundle/source/convergence.json` and
`bundle/process/process.stderr`. Retain the original input, private runtime,
actual producing JAR at its producing path and every partial or failed result.
Diagnose before a NEW output. Do not patch upstream source, truncate inputs,
repair identifiers/NaN, change settings silently or refresh old saved identities.

Saved native verification works on Windows and Linux using the identical retained
producing JAR. It verifies captured bytes, geometry, assignments and stopping-rule
arithmetic without rerunning R. It does not independently refit the graph or
curves, parse raw RDS, compare plot pixels or authenticate execution history.

The full unchanged source archives, license texts, notices and hashes are bundled.
Java geometry follows GPL-3 TrajectoryUtils; curve fitting remains in the separate
original runtime, including GPL-2 princurve. See `SOURCE.json` and `LICENSE-*`.
