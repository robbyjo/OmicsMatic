# Running a BEAST 2 core MCMC analysis

The `beast2 run-original` command runs the selected original BEAST 2 engine on a trusted, self-contained human or primate study XML. The XML supplies the alignment, substitution and clock models, priors, chain length, initialization, burn-in and logger intervals. The client preserves its decompressed bytes and passes the seed and thread count to BEAST. Qualification used OpenJDK 21 on Linux and the original Java likelihood implementation. [Primate controls](ORIGINAL.md) · [Source and runtime references](REFERENCES.json)

```sh
java -jar omicsmatic.jar beast2 run-original \
  --release 2.6.7 --xml Primates.xml --seed 128 --threads 1 \
  --beast-jar "$HOME/.local/opt/omicsmatic/treeannotator/2.6.7/beast.jar" \
  --out primates-seed128
```

Supply a new output directory. `--xml` accepts an uncompressed `.xml` or a `.xml.gz`. Supply one core `MCMC` run with data embedded in the document and at least one explicit file logger. Relative logger subdirectories are supported. The client resolves logger references defined by ID in the same document. An XML that includes other files, expects external alignment input or requires add-on classes needs a matching standalone BEAST installation and input layout. Use only trusted study XML.

| Option | Behavior |
| --- | --- |
| `--release` | Required. Select `2.6.0` or `2.6.7`. The adapter checks the supplied application's entire SHA-256. |
| `--beast-jar` | Path to the official `beast.jar`. If omitted, the client checks `BEAST2_JAR`, then `~/.local/opt/omicsmatic/treeannotator/<release>/beast.jar`. |
| `--java` | Executable for the BEAST child process. Defaults to the current Java installation. |
| `--seed` | Positive decimal integer. Default 1. Set it explicitly when comparing runs. |
| `--threads` | Positive thread count, or `-1` to use available cores. Default 1. The independent reproduction controls used one thread. |
| `--timeout-seconds` | Optional positive wall-clock limit. By default, the scientific process runs through completion. |

### Restore the historical engines

CompEvol distributes these two applications under LGPL-2.1-or-later. The release JAR retains its third-party notices. From the repository root, this existing restoration script checks official release members and installs both original JARs with their licenses. The references directory and the JSON manifest path are local paths.

```sh
python3 tools/literature/treeannotator/original_restore.py \
  --refs beast-release-refs --record beast-release-refs.json \
  --install-root "$HOME/.local/opt/omicsmatic/treeannotator"
```

For authorized GCS recovery of only the two engines, create new local directories and copy these exact generations. The same four filenames, full sizes, SHA-256 values and source URLs are recorded in [REFERENCES.json](REFERENCES.json).

```sh
mkdir -p refs/2.6.0 refs/2.6.7
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/treeannotator/2.6.0/beast.jar#1796599852399397' refs/2.6.0/
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/treeannotator/2.6.0/COPYING#1796599866579836' refs/2.6.0/
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/treeannotator/2.6.7/beast.jar#1796600005379637' refs/2.6.7/
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/treeannotator/2.6.7/COPYING#1796600037018261' refs/2.6.7/
sha256sum refs/2.6.0/beast.jar refs/2.6.7/beast.jar
```

| Release | SHA-256 of `beast.jar` |
| --- | --- |
| 2.6.0 | `a72e4a78ace3286aba552ca519fa182d14f631b9243b8d63f5ae8363957f492c` |
| 2.6.7 | `bd0973b2024a3f3ac4fb3f896900a732f1755b78b1212724360e0cac825f37ac` |

### Scientific outputs and recovery

Each MCMC starts from its XML in a fresh private directory. A successful result contains the original scientific files and provenance.

| Path | Check |
| --- | --- |
| `logs/<XML fileName>` | Every requested scalar or NEXUS logger must have its full expected series from state zero through the largest logging multiple at or below the chain length. Scalar records have the declared field count. A column named `posterior` must be numeric and finite. Each sampled tree parses, has a consistent tip set and original `STATE_` identifier, and belongs to a closed NEXUS block. |
| `run.state` | Original final checkpoint. Its sample index equals the XML chain length and its state nodes contain distinct IDs and data. |
| `runtime.log` | Original BEAST standard output and error, including initialization and runtime diagnostics. |
| `manifest.yaml` | Source XML and exact release hashes, seed, threads, requested and final chain length, and per-logger sample counts. |
| `analysis-status.json` and optional `WARNINGS.md` | Machine-readable completion status and recovery guidance. Nonfinite auxiliary logger values are reported with the affected file and count. |

BEAST 2.6.0 can produce a literal filename such as `test.$(seed).log` for a logger using `$(seed)`. BEAST 2.6.7 expands the same token, yielding `test.128.log` at seed 128. Use the filenames in the run manifest. A valid trace-only XML produces its scalar log and checkpoint. If the analysis requires posterior trees, define a tree file logger in the source model.

Exit 3 indicates a missing input, a mismatched or absent engine, or a required model class unavailable in that core release. Restore the pinned JAR and check the XML's package declarations and class names against its historical runtime. The later primate tutorial declaring `BEAST.base v2.7.4` needs a different installation; the retained historical `Primates.xml` runs on both qualified releases. Exit 2 indicates invalid options, an existing destination, a malformed or unsupported XML/model, a runtime error, a timeout or incomplete scientific output. Inspect `WARNINGS.md` and, when a child process started, `runtime.log`. Correct the issue and use a new output directory. Failed scientific products are discarded.

The study P041 describes a 30-million-state run with logging every 1,000 and reports checking effective sample sizes above 200. Chain completion and file consistency verify execution. Assess mixing and effective sample size for the parameters and data in each new biological analysis. [Historical study evidence](ORIGINAL.md)
