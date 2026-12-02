# Original GCTB 2.05beta R-eigen workflow

`org.jlinalg.cli.GctbToolsCli` runs the unmodified original Linux executable,
captures complete inputs and outputs, and checks the final SNP results with
native Java float posterior calculations. This is a scoped R-eigen component.
**GCTB family/catalog admission, RC, S and sparse workflows remain pending.**

**Check exit status and `COMPLETED.json` before using output.**

| Status | Required action |
|---|---|
| **SKIP3 / exit 3** | Skip dependent analysis. Separately provide the exact permitted executable/libraries or a supported complete input profile, then retry a NEW output directory. Keep WSL disabled. |
| **FAIL2 / exit 2** | No result is admitted. Inspect `FAILURE.json`, `WARNINGS.md`, `source/PROCESS.json` and both original logs. Resolve invalid data, integrity, capacity, process or numerical failure, then retry NEW output. |
| **Exit 0 with `COMPLETED.json`** | Run native `--verify` with the identical producing JAR. Review original warnings and the native audit before using scientific results. This does not establish convergence or biological validity. |

Original GCTB controls returned exit0 after negative residual variance and zero
SNP effects. The wrapper also requires complete scientific files, complete
iteration traces, finite values and a full native SNP projection; the original
exit code or “Analysis finished” footer alone cannot admit results.

Prepare the exact executable separately from the
[official GCTB distribution](https://gctbhub.cloud.edu.au/software/gctb/).
The selected executable is2,535,280bytes, SHA256
`feab142dccf914a992ad832c8111bc74980ee15d8b8861ae17c86023cff2fe7d`.
Analysis/binding never downloads or installs. Use an existing permitted native
Linux x86_64 host with `ldd`, `prlimit`, `taskset`, `nice` and Java17+.
The selected reproducible profile uses one original thread, one chain, default
original five-component priors and scaled genotypes. Other profiles are skipped
without silently changing settings.

```sh
java -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --export-preparation /absolute/new-notes
java -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --bind-runtime /absolute/gctb --out /absolute/new-binding
java -Xmx2g -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --request /absolute/request.json --out /absolute/new-analysis
java -Xmx2g -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --verify /absolute/new-analysis
java -Xmx2g -cp omicsmatic.jar org.jlinalg.cli.GctbToolsCli --replay-original /absolute/new-analysis --runtime /absolute/new-binding/runtime-binding.json --out /absolute/new-replay
```

A complete request follows. All paths must be absolute and normalized; the
output must be NEW and disjoint from inputs. Capacities reject whole operations
rather than retaining a prefix. Choose adequate Java heap and capacities for
your complete population. `memory_bytes` is the original process address-space
cap, not a hard aggregate job RAM quota.

```json
{
  "schema_version": 1,
  "runtime_binding": "/absolute/new-binding/runtime-binding.json",
  "model": "R",
  "ld_format": "eigen",
  "ld_reference": "/absolute/ldm",
  "gwas_summary": "/absolute/complete-effective.ma",
  "original_gwas_summary": "/absolute/original.ma",
  "annotation_file": null,
  "chain_length": 3000,
  "burnin": 1000,
  "thin": 10,
  "seed": 20261202,
  "threads": 1,
  "pi": null,
  "gamma": null,
  "unscale_genotype": false,
  "robust": false,
  "allow_original_restart": true,
  "allow_source_exclusions": true,
  "allow_original_numeric_coercions": false,
  "chains": 1,
  "limits": {
    "maximum_member_bytes": 1073741824,
    "maximum_output_bytes": 4294967296,
    "maximum_files": 1000,
    "timeout_seconds": 10800,
    "memory_bytes": 68719476736,
    "maximum_snps": 100000,
    "maximum_matrix_cells": 1000000000,
    "maximum_sparse_records": 100000000,
    "maximum_line_characters": 1048576
  }
}
```

The effective summary must contain every LD SNP exactly once, with compatible
same/reversed alleles and finite qualified values. Source numeric-prefix
conversions require explicit permission and appear with raw tokens in
`native/summary.jsonl`; values are never repaired. Duplicate/unknown IDs,
unsupported alleles/domains, missing input files and scientific failures are
refused. Missing reference summary rows are an unsupported profile (SKIP3).
Summary columns are positional `SNP A1 A2 freq b se p N`; original header labels
are preserved and discarded by the original reader, including the tutorial's
uppercase `FREQ BETA SE P` spellings. No header renaming is performed.
The reference directory contains complete `snp.info`, `ldm.info` and all declared
`block<ID>.eigen.bin` files, optionally the original `block<ID>.ldm.bin` files.
Unexpected extra/nested members are refused. Eigen columns are scanned for
finite values and unit norm; optional dense LD is scanned completely for finite
values. This is not an independent eigendecomposition or PSD proof.

The [official low-rank tutorial](https://gctbhub.cloud.edu.au/software/gctb/)
requires LD-reference SNPs to be present in GWAS input. When scientifically
appropriate, perform the original summary imputation explicitly before fitting:

```sh
gctb --ldm-eigen /absolute/ldm --gwas-summary /absolute/original.ma --impute-summary --out /absolute/new-imputed --thread 1
```

Supply its complete `new-imputed.imputed.ma` as the effective summary. Retain
both files and the original imputation command/logs. The optional
`original_gwas_summary` can be null; when provided it is byte-captured provenance
only. The Java fit workflow does not impute, authenticate preparation or infer
the relationship between the original and effective summaries. The original
imputation's allele/QC decisions are part of that explicit upstream operation.

The native audit reads all sparse records and implicit zeros, applies the
original float online mean/squared mean/PIP rules and allele/scaling projection,
and compares all five numeric fields in every final SNP row at the original
six/eight-decimal output precision. Complete original scalar/block parameter
traces are finite/shape checked for every iteration; their final parameter
summaries are not independently recomputed. One omitted dense negative-zero
sign occurred in the complete control: raw final tokens remain intact, while
the sparse stream cannot reconstruct the lost sign. NaN/Inf fit states are
failures; no clamping or imputation makes them valid.

`--verify` is portable, checks all captured file hashes and recomputes the whole
native audit; it does not reexecute or authenticate the original program.
`--replay-original` reruns the entire original chain and compares every scientific
file and native row byte. Only original date/time-bearing stdout/stderr are
excluded from byte comparison; both remain captured and semantically checked.
Runtime binding checks the exact executable and ldd-resolved library bytes.
Hashes do not prove build authenticity, source-to-binary equivalence or host
identity. Owned root/observed children and periodic file/wall limits are monitored;
escaped-child/aggregate resource containment is not claimed.

See [paper roles and remaining work](gctb205-pending.md),
[actual original failed/successful attempts](literature/gctb205-source-audit/ORIGINAL-CONTROL-ATTEMPTS.json)
and [native operator qualification](literature/gctb205-source-audit/NATIVE-SAMPLES-QUALIFICATION.json).
The tutorial's complete378-subject/15938-SNP population and source MAF selection
are retained. Six independent original attempts include five failures; none
gets catalog credit. An original low-rank R fit completed after explicit
60-SNP original imputation. RC still failed and remains pending. The control
is not an author-study reproduction or convergence assessment.
