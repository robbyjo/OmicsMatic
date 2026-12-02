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
