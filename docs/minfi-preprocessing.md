# Original minfi 1.40 preprocessing

**Qualified scoped original preprocessing; author recipes remain open.**
The [complete original-control qualification](literature/minfi140-runtime-validation/QUALIFICATION.json)
passed24 production/replay jobs on all six450K and threeEPIC arrays, with
628503570 scanned assay cells and132308334 native accessor comparisons.
All12 producing-JAR portable verifications passed. This is no independent
normalization refit, whole-package, author-cohort or biological validation.
The native prepared-value API has its separate
[qualified scope](minfi-native-values.md). Read the
[catalog roles and remaining work](minfi-catalog.md).

The embedded bridge README retains the producing source0fdebb90 snapshot,
written before the control run finished. This guide and its linked qualification
provide the current status; pending language in that embedded record is historical.

**Original warnings require review:** embedded-NUL IDAT strings, inferred-sex
inconsistency and source NA/NaN/Inf values remain visible and unchanged.
Upstream warns preprocessQuantile has only been tested with preprocessRaw;
the explicit Noob-to-quantile chain's execution pass does not establish its
statistical suitability or the unreported P086 quantile function. Review method
choice before using that chain. Original EPIC genomic profiles output865859
probes from866836 raw probes through source mapping; all arrays/raw probes were
supplied, and source output populations remain explicit.

Use an allowed x86_64 Linux host with an existing Docker daemon, Python3.12 and
Java17+. Keep local WSL disabled. Preparation installs into a new private
runtime under the exact official Bioconductor3.14 image with R4.1.3 and the
unchanged minfi1.40.0 archive. It never changes host R libraries. Reusable
450K/EPIC manifests, annotations and complete original controls have
[generation-pinned GCS copies](../tools/literature/minfi140/REFERENCE-GCS.json)
under the approved `gs://fhs-data/joehanes/omicsmatic/` prefix, with full
readback verification. Their exact public-origin bytes remain available for CI.

```sh
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.MinfiToolsCli --export-preparation /private/minfi-source
python3.12 -B /private/minfi-source/prepare_runtime.py --out /private/minfi-runtime --allow-install --allow-download
java -Xmx2g -cp omicsmatic-0.4.1.jar org.jlinalg.cli.MinfiToolsCli --runtime /private/minfi-runtime --samples samples.tsv --idat-root /data/arrays --profile noob --python /path/to/python3.12 --out /analysis/NEW
java -Xmx2g -cp omicsmatic-0.4.1.jar org.jlinalg.cli.MinfiToolsCli --verify /analysis/NEW
java -Xmx2g -cp omicsmatic-0.4.1.jar org.jlinalg.cli.MinfiToolsCli --replay-original /analysis/NEW --runtime /private/minfi-runtime --python /path/to/python3.12 --out /analysis/REPLAY
```

The TSV has exactly `sample_id` and `basename` columns. IDs must be unique
literal letters/digits/periods/underscores/hyphens, starting with a letter or
digit. Each relative basename must have complete `_Grn.idat` and `_Red.idat`
files under the input root. All samples run together. The initial profile
accepts uncompressed original IDATs and original450K/EPIC manifests; it does not
silently select probes, downsample arrays, force array types or change settings.
The [six450K](../examples/minfi-preprocessing/450k-samples.tsv) and
[threeEPIC](../examples/minfi-preprocessing/epic-samples.tsv) sample sheets
address the full original software controls installed in the private runtime.

| Profile | Original minfi1.40 operation with original defaults |
| --- | --- |
| raw | preprocessRaw |
| noob | preprocessNoob |
| illumina | preprocessIllumina: background correction and control normalization |
| quantile | preprocessQuantile |
| funnorm | preprocessFunnorm: default2 control PCs and source background/dye options |
| noob-quantile | preprocessNoob followed by preprocessQuantile on the MethylSet |

The last profile is an explicit software chain. P086 names1.40.0/Noob and later
quantile normalization without identifying that quantile function. P173 reports
450K background/control normalization and EPIC quantile normalization without
an edition. P185 chooses functional normalization over quantile without an
edition. These defaults do not establish unreported author choices.

**Warnings and required actions:** check the outer completion marker, exit code,
`WARNINGS.md`, `FAILURE.json`, `session/ORIGINAL-WARNINGS.txt` and
`session/metadata/original-preprocessing.stderr`. SKIP3/exit3 skips dependent
analysis when the exact permitted runtime/capability is missing. Supply the named
prerequisite through separate allowed setup, or retain the skip. FAIL2/exit2
admits no complete result for input, integrity, process, capacity, interruption
or numerical failure. Correct that cause and retry NEW paths. An inner R marker
alone does not admit the Java adapter. No analysis command downloads/installs.
P185 literally says to remove low detection P<0.001; this adapter does not
reverse or apply that paper-specific condition. Supply an explicit author QC
recipe before claiming that part of the analysis.

The offline analysis container uses the exact existing image, read-only runtime
and root filesystem, a256 PID limit and private scratch. Explicit capacities
are `--memory-gib` (default6), `--cpus` (2), `--wall-seconds` (3600),
`--workspace-gib` (32) and `--file-gib` (2). For larger cohorts, provision enough
resources and increase these named limits, for example `--memory-gib 128 --cpus 8
--wall-seconds 14400 --workspace-gib 512 --file-gib 64`. The controller requires
the requested memory plus1GiB reserve to be currently available on the native
Linux host. Replay inherits the captured capacities unless explicitly overridden.
The Java monitor separately bounds the owned Python/client process and the
complete output workspace. No capacity setting authorizes reducing the cohort. Only the recorded owned container
ID with the invocation's exact random label may be stopped after interruption.

Complete paired inputs, sample/probe axes, binary64 matrices with separate
NA/NaN payloads, original R object, original warnings and producing JAR are
captured. Portable verification requires that exact JAR and recomputes all
captured file identities and native complete-assay checks. It scans every
matrix cell and checks beta/M/CN accessors where Meth/Unmeth assays are available.
For quantile profiles, it derives Beta from the original stored M assay,
including overflowing inverse-logit NaN. For functional normalization, it derives
M from the original stored Beta assay; the source uses Illumina-offset Beta
conversion. These source profiles have different stored-assay precedence.
It does not independently refit a normalization model, decode IDAT probe
mapping, certify biological results or reproduce an author cohort. A fresh
original replay additionally compares all assay axes/matrices/marker counts
byte for byte on the exact provider. Retain actual study results according to
the study's policy; software validation outputs remain disposable after use.


The original pthread-enabled preprocessCore1.56 build failed in both complete
cohorts with pthread_create error22 during quantile/functional normalization.
Raw, Noob and Illumina-control profiles passed twelve complete original jobs
including fresh replay; this supplies no whole-minfi family credit. The qualified
explicit provider keeps minfi1.40 and the dependency source unchanged, compiling
preprocessCore1.56 with its upstream-supported `--disable-threading` option.
Preparation records the exact archive, configure flag and resulting library,
and checks the library's direct symbols for absence of pthread creation/join.
These build flags are a new-analysis choice, not inferred historical author
flags. Use NEW runtime/output paths; never patch a namespace, suppress the
original failure, reduce input arrays/probes or silently switch providers.

The packaged entry point is standalone, consistent with the earlier BOLT/GWAMA
workflows: `java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.MinfiToolsCli --help`.
The shared root dispatcher and build file stay byte-identical to their earlier
catalog-qualified sources. Maintained bridge sources are mirrored byte for byte
in normal packaged resources; contributors check with
`python -B tools/literature/minfi140/sync_resources.py --check` and explicitly
synchronize reviewed source edits with `--write`.
