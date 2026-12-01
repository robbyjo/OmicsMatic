# GWAMA complete cohort workflow

This interface runs the unmodified original **GWAMA 2.2.2** executable and audits
the complete declared cohort in Java. It supports quantitative BETA/SE and binary
OR/lower-CI input, fixed and DerSimonian–Laird random effects, source allele
reconciliation, positional column aliases, exclusion filters, genomic control,
sex strata and the original marker map reader.

**The supported 2.2.2 cohort profile is qualified on Windows and Linux.**
The [qualification record](literature/gwama-workflow-validation/QUALIFICATION.json)
covers 22 complete original-program controls, 8,836 input rows and 12,685 numeric
comparisons per platform, plus 28 failure/skip checks. All 22 Windows result
bundles were also verified on Linux using their identical producing JAR. This
does not reproduce an author's cohort selection or paper-specific recipe; see
[remaining paper scope](literature/GWAMA_WORKFLOW_DEVELOPMENT.md).

## Warnings and required actions

- **Exit 3 / SKIP3:** the runtime or an input is missing, execution is forbidden,
  or the requested profile is unsupported. Skip dependent analysis. Separately
  obtain a permitted, qualified runtime and build record, bind it, and retry
  using a new output directory. Analysis and binding never install anything.
- **Exit 2 / FAIL2:** data, integrity, capacity, process or numerical validation
  failed. No completed result is admitted. Read `FAILURE.json`, `WARNINGS.md`,
  `source/PROCESS.json`, and every original trace before correcting the problem
  and retrying a new output directory. Partial tables are diagnostic material.
- Inspect `native/diagnostics.jsonl` and `native/contributions.jsonl`, including
  source exclusions and duplicate rows. Choose the diagnostic policy explicitly.
  `reject-source-errors` refuses any original error group;
  `retain-source-decisions` permits only errors reconciled with the complete
  native row census. This does not make excluded rows contributing observations.

Only a directory containing `COMPLETED.json` and passing verification is an
admitted result. Retain the identical producing JAR, the permitted runtime and
binding, and actual study inputs. The executable is not bundled. Local WSL stays
disabled; Windows and Linux use separate qualified native providers.

## Prepare and bind the runtime separately

Use the assembled project JAR, replacing paths below with absolute paths.

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GwamaToolsCli --export-preparation NEW_PREPARATION
python -B NEW_PREPARATION/prepare_reference_runtime.py --out NEW_RUNTIME
```

The exported helper downloads checksum-pinned original GWAMA and zlib sources
and builds an unmodified private executable. On Windows, its explicit
`--bootstrap-windows-compiler` option obtains the pinned isolated compiler.
It does not change the global environment. Do not run preparation if your
environment forbids installation or compilation; record SKIP3 instead. Read its
`READY.json` for the resulting executable and `BUILD.json` paths, then bind:

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GwamaToolsCli --bind-runtime ORIGINAL_EXECUTABLE --build-record BUILD.json --out NEW_BINDING
```

Binding checks the complete saved source/build identity, the exact qualified
executable/provider fingerprint and its actual version probe. An unknown build
requires separate qualification; changing stored hashes does not qualify it.
These checks establish integrity, not the authenticity of an arbitrary supplied
build record, CPU or host libraries.

## Declare the entire cohort

Every option and capacity below is required. Paths must be canonical, normalized
absolute paths; expand Windows 8.3 aliases such as `RUNNER~1` before preparing a
request. File guards reject aliases and links. Reader choice is explicit:
`plain` or the source `gz` reader. `sex` is
`null`, `M` or `F`; sex analysis requires M/F for every cohort.

```json
{
  "schema_version": 1,
  "operation": "GWAMA222_COMPLETE_COHORT",
  "edition": "2.2.2",
  "runtime": "/absolute/NEW_BINDING/runtime-binding.json",
  "cohorts": [
    {"label": "study-A", "file": "/absolute/study-A.txt", "reader": "plain", "sex": null},
    {"label": "study-B", "file": "/absolute/study-B.txt", "reader": "plain", "sex": null}
  ],
  "marker_map": null,
  "options": {
    "quantitative": true,
    "random_effect": false,
    "input_genomic_control": false,
    "output_genomic_control": false,
    "sex_analysis": false,
    "no_alleles": false,
    "indel_alleles": false,
    "direction_p_threshold": 1,
    "column_aliases": {},
    "filters": []
  },
  "diagnostic_policy": "reject-source-errors",
  "capacities": {
    "maximum_input_bytes": 1000000000,
    "maximum_decoded_bytes": 2000000000,
    "maximum_input_rows": 10000000,
    "maximum_markers": 2000000,
    "maximum_cohorts": 100,
    "maximum_line_bytes": 1048576,
    "maximum_output_rows": 20000000,
    "maximum_output_bytes": 8000000000,
    "maximum_member_bytes": 4000000000,
    "maximum_files": 10000,
    "timeout_seconds": 3600
  }
}
```

Use Windows absolute paths with escaped backslashes in Windows JSON. Captured
files receive positional filenames for stable source invocation; contents,
biological identifiers and cohort order are preserved. Repeated cohorts are not
silently removed, and sample overlap is not inferred or corrected.

Column aliases append to the source defaults; the last matching physical header
column wins, including duplicate names. Supported alias roles are `marker`,
`ea`, `nea`, `strand`, `eaf`, `n`, `beta`, `se`, `or`, `or_95l` and `or_95u`, each
mapped to a list of literal ASCII names. The source does not expose an IMPUTED
alias option. A filter is, for example,
`{"column":"INFO","operator":"<","value":0.8}`. All six source operators
`==`, `!=`, `>`, `>=`, `<`, `<=` exclude a row when the condition matches.

```text
java -Xmx4g -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GwamaToolsCli --request REQUEST.json --out NEW_ANALYSIS
java -Xmx4g -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GwamaToolsCli --verify NEW_ANALYSIS
java -Xmx4g -cp omicsmatic-0.4.1.jar org.jlinalg.cli.GwamaToolsCli --replay-original NEW_ANALYSIS --runtime BINDING.json --out NEW_REPLAY
```

`--verify` uses captured inputs and source outputs; original paths and the
executable need not be available. It recomputes all native tables and checks the
saved byte inventory. It does not execute or authenticate C++. Fresh replay runs
the complete original cohort again and compares all six raw traces and all five
native tables byte for byte, using the same qualified platform.

## Source behavior and practical limits

- Binary SE comes from OR and its lower 95% limit only. The upper CI input is
  unused by the original. Random-effects output retains fixed-fit Q and I².
- Source input genomic control scans all valid effect/SE rows, including later
  duplicates and invalid alleles. **Filters combined with input GC are SKIP3**:
  that original scan has an uninitialized loop index. Supply a deliberately
  prepared, documented filtered cohort if appropriate; no flags are removed or
  inputs filtered automatically.
- The original output-GC odd population uses index `n/2-1`. Its sex-specific
  even population also differs from the ordinary median. Overall populations
  below two and sex-specific populations below three are undefined and FAIL2.
  Input and output GC are distinct from caller-supplied LDSC SE inflation.
  An input-GC lambda that would overflow the original 11-byte decimal-formatting
  buffer also fails before original execution; it is never clamped.
- The plain and gzip indel readers differ for negative-strand single-base
  alleles. Gzip retains LF in its final token; an unrecognized mandatory header
  fails instead of being repaired. Literal transparent gzip-reader behavior is
  retained. Unsupported encoding/control bytes are SKIP3; malformed numbers,
  NaN/Inf input, truncated widths and source integer overflow are FAIL2.
- The map reader ignores its first physical line and uses the last assignment
  for a marker. No `X`-to-integer conversion or identifier repair is inferred.
  Missing N/EAF and source direction `?` states stay distinct from zero.
- Printed source numbers and full native values are separate. Every numeric
  cell has a comparison record; underflow, display overflow and source IEEE
  states are retained explicitly. Native row/byte limits cover the complete
  generated tables. Cohort projection requires sufficient Java heap; exhaustion
  fails without admitting a prefix. Process controls monitor workspace sizes,
  wall time and owned observed processes; they are not hard OS RAM/CPU quotas.

The official version command reports **2.2.2**, while its analysis log says
**2.1**. This does not reproduce historical 2.1 for P128. P074's explicit LDSC,
MAF and heterogeneity sensitivity steps and P105's separate METAL/replication
steps require their own declared inputs and workflow contracts. See the
[source review](literature/gwama-source-audit/SOURCE-REVIEW.json) and
[native mathematics guide](gwama-native-math.md).
