# Exact nf-core container runtime setup

This separate setup kit reconstructs the existing **Apptainer 1.5.5-1** private
provider used by the original nf-core adapters. It checks every file, directory
mode and internal symbolic link against the unchanged **350-entry inventory**.
It uses the unchanged [upstream installer](https://github.com/apptainer/apptainer/blob/v1.5.5/tools/install-unprivileged.sh),
the exact upstream RPM, 22 pinned dependency RPMs and nine frozen repository
responses. It never selects newer packages from a live directory listing.
Apptainer's [original license](https://github.com/apptainer/apptainer/blob/v1.5.5/LICENSE.md)
and third-party terms remain applicable; this project distributes no runtime RPMs
or installed binaries. The repository-response fixture records package-resolution
inputs, not an endorsement of every package listed by those repositories.

**Qualified scope:** the observed Ubuntu 22.04 runner reproduced the complete
original provider and passed all eleven packaged setup/refusal controls. Windows
passed actual JAR export and standalone read-only planning. Both Linux jobs passed
all twelve Python tests and both Java tests. See the
[frozen qualification](literature/nfcore-container-setup-validation/QUALIFICATION.json)
and [run 46743149114](https://github.com/robbyjo/OmicsMatic/actions/runs/46743149114).
No new tool-family or paper-review credit follows from setup. Source image
execution and complete nf-core analysis qualification remain separate.

## Warnings and required actions

**SKIP3 / exit 3: skip dependent analysis.** Supply missing exact prerequisites
or use an allowed Linux host. Installation and downloads need separate explicit
flags. The kit never invokes or enables local WSL, runs sudo, changes namespace
policy or modifies system Python. If namespaces or installation are forbidden,
retain the skip and ask the host administrator for an approved execution
environment; do not change security settings to make the probe pass.

**Observed Ubuntu 24.04 runner restriction:** namespace mapping failed with
`unshare: write failed /proc/self/uid_map: Operation not permitted`. The runtime
installation was skipped with exit 3, and its CI job and the overall run are
recorded as failures. This is not a passing Ubuntu 24.04 installation. Use an
approved environment with the required namespaces, such as the validated
Ubuntu 22.04 runner profile, or keep dependent analysis skipped. Other hosts must
pass their own current permission and image-health checks.

**FAIL2 / exit 2: no prerequisite completion admitted.** Read `WARNINGS.md`,
`FAILURE.json`, `failure.stacktrace` and the named process traces. Resolve the
integrity, capacity, extraction or execution failure and retry new paths. Existing
homes, reports, corrupt cache entries and partial downloads are never overwritten
or silently refreshed. Fingerprints establish integrity of the selected observed
provider, not independent build authenticity.

## Export and plan before installing

Build the current executable JAR, then export a new standalone kit:

```text
java -cp omicsmatic.jar org.jlinalg.cli.NfcoreContainerSetupCli --export-setup NEW_KIT
python3 NEW_KIT/prepare_runtime.py --plan
```

Export works without a Linux runtime. Actual preparation requires x86_64 Linux,
Python 3.11+, `rpm2cpio`, `cpio`, `unshare`, bash and ordinary system utilities.
The plan lists present/missing executables and the complete storage/download
budget. Where permitted, install missing extraction utilities separately, for
example `apt-get install rpm2cpio cpio util-linux`; the helper does not install
system packages. No omics reference database is downloaded by this kit.

The locked downloads total **55,226,080 bytes**. The installed regular files total
**163,798,052 bytes**; at least 512 MiB free space is required for the complete
provider, its archives and extraction work. Provision the full selected pipeline
images, source, engine, references and work space separately. For example, the
fourteen locked Hi-C images alone total 2,150,473,852 bytes. These are software
prerequisites, not a complete Hi-C analysis capacity estimate.

## Prepare or check the exact private home

Use normalized absolute ASCII paths with existing parents. Home, report, cache
and optional offline archive directory must be disjoint and free of linked
ancestors. The report must be new. Paths incompatible with the upstream shell
installer are refused without renaming.

```text
python3 NEW_KIT/prepare_runtime.py --home /private/NEW_RUNTIME --out /private/NEW_REPORT --cache /private/CACHE --allow-install --allow-download
```

Omit `--allow-download` to use only SHA-256-named cache entries or exact files in
`--archive-dir /private/ORIGINAL_ARCHIVES`. The lock lists every original filename
and hash. The kit preserves the literal `.rpm` filename when passing the selected
provider to the upstream installer. Repository selection stays offline and
bounded to the frozen responses; an unknown installer URL fails.

An existing home is checked without installation:

```text
python3 NEW_KIT/prepare_runtime.py --home /private/EXACT_RUNTIME --out /private/NEW_CHECK
```

Require exit zero and `COMPLETED.json`, including the literal `1.5.5-1` provider
version and the full unchanged inventory. The namespace probe is a short owned
child process. It does not establish that every SIF image can execute. Each
pipeline's existing image-health gate must still pass with every exact image.
Use this home as `container_home` in the original nf-core request only after all
other exact prerequisites are prepared. Setup alone admits no scientific result,
whole pipeline, author recipe, paper replication or extra family credit.

Check the committed source and scoped qualification without installing anything:

```text
python3 tools/literature/nfcore_container/verify_qualification.py
```

## Development-output cleanup

After validation and main publication, cleanup removed20 verified generated
local targets (718362162 logical bytes), including development JARs, compiler
outputs, duplicate kits, logs and downloaded CI metadata ZIPs. D: free space
increased by747061248 bytes during the measured interval; unrelated concurrent
activity is included. Required runtimes, actual study data and original inputs
remain intact. Two own terminal CI metadata artifacts totaling63613 bytes were
also retired. The compact qualification, original inventory, source fixture and
recovery commands remain committed. See the
[cleanup receipt](literature/nfcore-container-setup-validation/CLEANUP-20261201.json)
and [retirement receipt](literature/nfcore-container-setup-validation/ARTIFACT-RETIREMENT.json).
