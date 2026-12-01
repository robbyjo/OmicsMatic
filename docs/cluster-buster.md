# Original Cluster-Buster scanning from OmicsMatic

`org.jlinalg.cli.ClusterBusterToolsCli` runs the pinned original scanner on
every supplied sequence and every complete motif group. Java captures the
inputs, validates complete matrix rows, preserves source output and builds
positional tables for later verification. The HMM remains the original
Cluster-Buster operation. Each group file can contain multiple PWMs; motifs in
that file are scanned together. Groups and duplicate labels remain separate
by position.

The selected source is [weng-lab/cluster-buster commit
06fee8b](https://github.com/weng-lab/cluster-buster/tree/06fee8b987dec6c1202073fa4f6532016138b635).
Its original code is compiled without modifications using the recorded GNU
static build profile. The project supplies its own adapter, preparation helper
and exact source identities. Prepare the upstream source and executable
privately using the official installation approach. No upstream source or
binary is bundled in this repository. The source lock records the available
file-specific permission notices without asserting a project-wide license.

P047 and P061 describe grouped-PWM scanning within SCENIC+ over DMRs, using
49,504 PWMs grouped into 8,045 clusters by the SCENIC+ authors. Scanner editions
and scan options are unreported. P061 additionally describes cisTarget
enrichment and leading-edge assignment; its NES > 3 rule is a cisTarget rule.
P065 explicitly reports Cluster-Buster `-c 0 -m 3` on TF-MoDISco-derived `.cb`
patterns over all mutational steps and random sequences. Pattern discovery,
group membership, hit merging and random-score thresholds remain separate
parts of the author workflows. In particular, the standard-deviation convention
and BEDTools merge arguments are unreported. No complete author recipe or
biological result is certified by this adapter.

**Warnings and required actions:** missing, forbidden or unsupported
prerequisites produce **SKIP3/exit3**. Skip dependent assessment and provide
the exact permitted executable and build record separately. Data, integrity,
whole-population capacity, process, interruption or numerical failures produce
**FAIL2/exit2**: no completed prefix. Read `WARNINGS.md`, `FAILURE.json`, each
`source/group-N/PROCESS.json` and `worker/stderr.log`; diagnose and retry new
paths. Analysis and binding never install or download. Keep local WSL disabled.

Export preparation sources from an assembled project JAR:

```text
java -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --export-preparation NEW_PREPARATION
python -B NEW_PREPARATION/prepare_runtime.py --fetch-source --out NEW_PRIVATE_SOURCE
python -B NEW_PREPARATION/prepare_runtime.py --build --source ABSOLUTE_SOURCE --compiler ABSOLUTE_GNU_GXX --out NEW_PRIVATE_RUNTIME
java -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --bind-runtime ABSOLUTE_CBUST --build-record ABSOLUTE_BUILD_JSON --out NEW_BINDING
```

The helper uses Python 3.11 or later and an existing permitted GNU C++ compiler.
Its Windows build uses a standalone compiler and static executable; native
Linux uses the recorded GNU toolchain. The build records source hashes,
compiler/version/flags and the executable hash. Source and compiler downloads
are preparation steps. Keep the executable and immutable runtime binding for
analysis; the compiler is not needed to run the prepared scanner. A changed
binary requires investigation and a separate new binding. Do not refresh old
binding hashes.

Requests use normalized absolute input paths. `groups` is the complete declared
population, and every `.cb` file is retained byte for byte:

```json
{
  "schema_version": 1,
  "operation": "ORIGINAL_CLUSTER_BUSTER_COMPLETE_GROUPS",
  "runtime": "/absolute/binding/runtime-binding.json",
  "fasta": "/absolute/regions.fa",
  "groups": [{"label": "literal group label", "matrices": "/absolute/group.cb"}],
  "options": {
    "cluster_score": 0, "motif_score": 3, "expected_gap": null,
    "local_range": 100, "background_padding": 0,
    "mask_lowercase": false, "pseudocount": 0.375,
    "keep_top": 0, "genomic_coordinates": null, "tau": 0, "output_format": 5
  },
  "capacities": {
    "maximum_input_bytes": 100000000, "maximum_sequences": 10000,
    "maximum_total_bases": 100000000, "maximum_sequence_bases": 10000000,
    "maximum_groups": 10000, "maximum_motifs": 100000,
    "maximum_motif_width": 10000, "maximum_scan_cells": 10000000000000,
    "maximum_output_rows": 10000000, "maximum_output_bytes": 1000000000,
    "maximum_member_bytes": 500000000, "maximum_files": 100000,
    "timeout_seconds": 1200
  }
}
```

The example explicitly selects P065's two reported score thresholds. Other
values are caller choices; they are not inferred author settings.
`expected_gap: null` leaves original file/default gap handling intact. Set a
number to pass `-g`. `genomic_coordinates: null` leaves names/coordinates as the
original default; 0 or 1 passes the corresponding original `-G` convention.
`keep_top: 0` retains all original clusters; positive values select the
caller's explicit original top-cluster behavior. `tau` exposes the upstream
`-e` parameter. Output formats 0–5 remain available, with every original
stdout/stderr byte retained. Formats 4/5 also have structured tables; formats
0–3 retain every text line and the complete-input footer. No-hit omissions
remain omissions and are never filled with zero scores.

```text
java -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --request REQUEST.json --out NEW_RESULT
java -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --verify SAVED_RESULT
java -cp omicsmatic.jar org.jlinalg.cli.ClusterBusterToolsCli --replay-original SAVED_RESULT --runtime ABSOLUTE_BINDING.json --out NEW_REPLAY
```

The original scanner uses the first whitespace-delimited word of an identifier.
The full input header remains in the census as provenance. Duplicate names and
all source ordering remain; Java uses positional indices to keep records
distinct. Source scores are printed to **three significant digits**. Derived
numbers describe those printed values, with their original strings retained;
they do not recover unrounded internal HMM scores. Ranking output uses
zero-based sequence numbers; BED output uses one-based sequence numbers.

The native ASCII reader preserves original comments, ignored nonletters,
unknown bases and explicit lowercase masking behavior without changing input
bytes. It streams input censuses and rejects incomplete matrix rows rather
than admitting an upstream truncated-input prefix. Empty sequences are invalid
for the original scanner. Non-ASCII inputs are outside the selected profile;
Windows Ctrl-Z is refused because it would terminate text input early.

Native `--verify` requires the identical producing JAR. It recomputes complete
input censuses and every derived table from captured original output without
the executable or original input paths. It does not reexecute the HMM or
authenticate captured source output. `--replay-original` runs every original
group again and compares every stdout/stderr and native-table byte. Retain the
producing JAR and required executable/binding with actual study results.

The original-batch wall limit and periodic file/workspace checks are monitored
limits, not OS memory/CPU quotas or a guarantee about escaped children.
Whole native output tables require each original output file below 2 GiB and
adequate Java heap. Capacity failures never admit a completed prefix. Actual
user study inputs/results are preserved; generated software controls and
temporary build/download caches are removed after validation/publication.

The [Windows/Linux qualification](literature/clusterbuster-workflow-validation/QUALIFICATION.json)
records 16 Java tests on both systems, 13 complete original-scanner comparisons
and 19 real refusal controls per original-runtime platform. Every control
passed native verification and fresh original replay. The larger control
retained all 64 groups, 512 matrices and 128 sequences. Both opposite-platform
verifications passed on that complete capture without the original executable
or producer input paths. These are synthetic software controls.

The required private Windows executable and binding remain installed; paths,
hashes and restoration instructions are in
[LOCAL-RUNTIME.json](literature/clusterbuster-workflow-validation/LOCAL-RUNTIME.json).
The compiler is not an analysis prerequisite. Assemble the current Java entry
point with the project's `executableJar` Gradle task. Keep the producing JAR
with actual study results. The separate [catalog admission](clusterbuster-catalog.md)
records the three primary paper roles, two appended reviews and one upstream
family credit; this computational qualification remains unchanged.
