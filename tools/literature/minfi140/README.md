# Original minfi1.40 preprocessing development

This work prepares the reported minfi1.40.0 edition on the exact official
Bioconductor3.14 image containing R4.1.3. It addresses the incompatible modern
GenomeInfoDb class exports recorded in the native-value checkpoint. No namespace
or upstream function is patched. The chosen runtime is an explicit software
profile, not an inferred author host.

`RUNTIME-BASE.json` fixes the image manifest/config and source archive. The CRAN
snapshot is2022-04-13, the archived last-build date documented by BiocArchive.
`REFERENCES.json` fixes complete original450K/EPIC control packages, all18 IDATs,
and matching complete manifest/annotation packages. The GCS receipt records
create-only copies and full exact-generation readback. Linux CI retrieves their
exact public-origin bytes without GCS credentials. Keep local WSL disabled.

Inspect before installation:

```text
python -B tools/literature/minfi140/prepare_runtime.py --plan
```

On an allowed Linux host with an existing permitted Docker daemon:

```text
python -B tools/literature/minfi140/prepare_runtime.py --out /private/NEW_RUNTIME --allow-install --allow-download
```

Preparation mounts only a new private runtime root and uses the exact image.
It never changes a host R library or host security settings. The installation
has explicit network access; later analysis must use a completed provider with
image pulls and network disabled. Package files, versions, source warnings,
repositories and complete library fingerprints remain recorded.

**Development status:** the compatible namespace and complete original
preprocessing graphs are not qualified until their actual executions pass.
This setup marker alone admits no Noob, Illumina, quantile, functional,
Noob-then-quantile, paper, family or biological result. The existing native
prepared-value API remains separately qualified.

**SKIP3:** skip dependent analysis when a required allowed runtime or capability
is unavailable; supply the exact named prerequisite separately or retain the
skip. **FAIL2:** no complete result for invalid data, source/integrity, process
or capacity failures. Read metadata traces and original R stderr, preserve the
failure cause and use NEW paths. Never reduce arrays/probes, alter an original
method, silently switch editions or restart a live/indeterminate attempt.

## Complete-cohort preprocessing controller (qualification pending)

Supply a TSV with exactly `sample_id` and `basename` columns. Each relative
basename under `--idat-root` must have both `_Grn.idat` and `_Red.idat` files.
Files and sample IDs are captured without coercion; compressed or encrypted
IDAT editions are outside this explicit first profile. Every supplied sample
is processed together. No array, probe, chromosome or author-specific QC subset
is silently selected.

```text
python -B tools/literature/minfi140/preprocess.py --runtime /private/COMPLETED_RUNTIME --idat-root /data/arrays --samples /data/samples.tsv --profile noob --out /analysis/NEW_RESULT
python -B tools/literature/minfi140/preprocess.py --verify --out /analysis/NEW_RESULT
java -cp omicsmatic.jar org.jlinalg.omics.methylation.MinfiMatrixAudit /analysis/NEW_RESULT
```

Profiles are `raw`, `noob`, `illumina`, `quantile`, `funnorm` and explicit
`noob-quantile`. They call the named original1.40 functions with their original
default arguments. The last profile chains the two original operations; it is
an explicit software profile, not an inferred author function choice. Analysis
uses an existing exact image with `--pull=never`, `--network=none`, read-only
runtime and root filesystem, a new owned output mount and a private temporary
filesystem. Only the separately authorized setup can download/install packages.

Outputs retain the original R object, complete paired inputs, sample/probe axes,
full binary64 column-major assays, separate R NA/NaN payloads, original warnings,
source/runtime identities and command traces. `--verify` checks the complete
captured bytes without Docker. The Java auditor scans every assay cell and
checks the available MethylSet beta/M/CN accessors against native Java methods.
It does not independently refit a Noob, quantile or functional-normalization
model, or reconstruct probe intensities from raw IDAT bytes. RatioSet output
fits remain original R results.

The manual CI job now prepares the original runtime and executes/replays all
six profiles on all six450K and all threeEPIC original control arrays. It audits
complete tables, source-marker counts and fresh-run byte equality. A failed
profile remains failed and prevents whole-family admission. These source files
alone do not claim a passed runtime, positive normalization result or minfi
catalog credit; inspect the recorded actual qualification before using them.

The packaged standalone `org.jlinalg.cli.MinfiToolsCli` command exports this source, executes whole cohorts,
performs native admission and supports portable verification and fresh original
replay. See `docs/minfi-preprocessing.md` in the repository. Its Linux execution
still needs actual qualification; local build/contract success supplies no
normalization or catalog credit.

Trial46799472634 successfully installed and loaded original minfi1.40.0 and
all seven complete reference packages under R4.1.3. Provider finalization then
rejected original package symlinks, so all normalization graphs were skipped.
The revised provider records every original link without changing it. Only
contained relative regular-file targets and exact-image `html/R.css` targets
are supported; other links fail with their full path/target for review. Image
CSS identities are measured inside the exact read-only original image; host
paths are never substituted. Source-archive fingerprints and license declarations
are also recorded. Runtime payloads are not exported to GitHub; CI retains only
validation metadata. The full graph trial must pass before admission.


The original pthread-enabled preprocessCore1.56 build failed in both complete
cohorts with pthread_create error22 during quantile/functional normalization.
Raw, Noob and Illumina-control profiles passed twelve complete original jobs
including fresh replay; this supplies no whole-minfi family credit. The next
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
