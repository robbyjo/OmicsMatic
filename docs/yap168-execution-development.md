# YAP1.6.8 execution development

The native read splitter is qualified separately. Complete one-pass snmC and
two-pass snm3C execution and catalog admission remain pending. This prerequisite
installer runs no user analysis and earns no additional tool-family credit.

Both primary Methods explicitly specify Cutadapt2.10, Picard3.0.0,
SAMtools1.9 and ALLCools1.0.8:
[P053](https://doi.org/10.1038/s41586-023-06819-6) and
[P061](https://doi.org/10.1038/s41586-023-06805-y). Their Bismark0.20 and
Bowtie2.3 labels leave patch versions unspecified. The unmodified deposited
two-pass template uses Bowtie1. Preserve that source discrepancy; do not choose
an engine silently.

On an authorized Linux x86_64 host with CPython3.8.18 and Java17 or newer:

```text
python -B src/main/resources/org/jlinalg/omics/yap168-runtime/prepare_runtime.py --out /private/NEW_runtime --allow-download
```

Use `--offline-directory /exact/files` instead of `--allow-download` to avoid
network access. Supply every complete file using its exact `filename`, byte
size and SHA-256 from the new PROFILES.json, the referenced whole CEMBA source
profile, and the existing Bismark SAMtools1.9 source profile (named
`samtools-1.9.tar.bz2`). Existing outputs are refused intact. No system Python,
package manager, pre-existing environment or completed Bismark installation is
modified. Keep local WSL disabled. System build prerequisites are inspected and
installed only through the separate explicitly permitted setup step used by
the manual GitHub Actions workflow.

Cutadapt2.10 requires dnaio0.4.2 and xopen0.8.4; these are isolated from the
qualified splitter/contact environment's dnaio1.2.2 and xopen1.9.0. The second
private environment installs the entire unmodified ALLCools1.0.8 wheel with the
real NumPy/Pandas/PySAM closure required by `bam-to-allc` and `extract-allc`.
It deliberately does not supply the dependencies of other ALLCools commands.
This is a declared supported command context, not a reconstruction of the
authors' full historical environment. CPython3.8.18, bedtools2.30.0 and the other
transitive pins are explicit context choices, not paper-reported versions.

The installer retains whole original CEMBA/SAMtools source packages, verifies
every installed original wheel payload, builds SAMtools/HTSlib1.9 from a private
source copy, supplies genuine bgzip/tabix and bedtools binaries, and imports
the whole original contact module with real dependencies. Picard remains its
unmodified original3.0.0 JAR. Complete environment inventories and version/load
probes accompany the completed binding. Hashes and load probes establish
prerequisites only; full command execution still needs qualification.

The unchanged Picard3.0.0 `MarkDuplicates --version` command prints
`Version:3.0.0` and returns1. Setup requires that exact informational exit and
banner. Build, install and ordinary executable probes still require exit0;
this exception does not apply to a MarkDuplicates analysis.

**SKIP3 / exit3 means dependent analysis must be skipped.** Read the prominent
`WARNINGS.md`, `FAILURE.json`, install plan and numbered command logs. Supply
permitted exact offline files, build headers/compiler or supported runtimes and
retry in a new directory. Setup never enables WSL. **FAIL2 / exit2** indicates
invalid paths, changed source/download integrity or an invalid version probe;
there is no completed setup or admitted prefix. Preserve the failed setup while
investigating its cause. Existing outputs are never overwritten.

Manual workflow: `.github/workflows/yap168-execution-validation.yml`. It currently
qualifies prerequisite setup and refusal behavior only. Full pipeline execution,
paper QC, biological replication and catalog admission are still pending.

The separate prerequisite setup passed all18 original build/install/version/
import commands and three actual refusal controls in
[run46400535932](https://github.com/robbyjo/OmicsMatic/actions/runs/46400535932),
source `fb06142a67f355db776d8fbef788dff0435d9d45`. It verified37 Cutadapt-environment
and3,727 methylome-environment original wheel payload files. See the
[qualification receipt](literature/bismark-paused-checkpoint/YAP-EXECUTION-PREREQUISITES-20261130.json).
This does not qualify full YAP execution or add catalog credit. Temporary
software-development output is retired after publication; rerun the manual
workflow for fresh diagnostics.
