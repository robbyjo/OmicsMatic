# YAP1.6.8 execution development

The Java one-pass snmC/two-pass snm3C adapter passed all six complete original/
packaged source contexts in
[run46409141495](https://github.com/robbyjo/OmicsMatic/actions/runs/46409141495),
source `be48e789513e92c3013f7ed96dd1b427979e193d`. Windows and Linux each passed106
focused tests with one optional saved-controls JUnit skip. Independent original
execution compared12 positive cells,108 entire BAM populations,64 complete
decoded FASTQ/report files and12 context-count CSVs;18 negative native cohorts
were refused without a completed prefix. See the
[scoped qualification](literature/bismark-paused-checkpoint/YAP-MAPPING-QUALIFICATION-20261130.json).
Catalog admission and whole-goal completion remain pending. Prerequisite setup
continues to run no user analysis or grant analysis qualification by itself.

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.Yap168ToolsCli --example
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.Yap168ToolsCli --export-setup NEW_DIRECTORY
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.Yap168ToolsCli --request MAPPING.json --out NEW_DIRECTORY
```

Requests declare the entire already-demultiplexed cell FASTQ cohort, exact
runtime bindings, complete original reference/chromosome sizes, trimming and
split parameters, methylation context, contact gap and whole-cohort capacities.
`DEPOSITED_TEMPLATE` selects Bowtie2.3.0 for one pass and Bowtie1.3.1 for two
passes. `METHODS_BOWTIE2` explicitly selects Bowtie2.3.0 for two passes instead;
this variant must not be relabeled as the deposited template. Bismark0.20.0 and
0.20.1 are explicit supported source tags, not inferred author patch versions.

R1 maps as single-end PBAT and R2 as single-end directional. The first adapter-removal command retains Cutadapt2.10 defaults. The second
command retains its literal `-O6`, quality20 and minimum30 settings. Source stream stages are materialized into full captured files before
the next stage; no source FASTQ records are repaired or omitted. Two-pass mode
uses the separately qualified native splitter on all first-pass unmapped reads.
The original SAMtools merge, MAPQ10, coordinate sort and per-end Picard
deduplication order is preserved. ALLCools consumes the merged deduplicated ends.
One-pass mode extracts the source-selected merged CGN/HCGN population. Two-pass
contacts consume merged, name-sorted **pre-Picard** ends and execute the whole
unchanged original contact module, retaining its optional full split tables.

The Java runtime gate checks complete source/installed inventories and verifies
every original installed wheel file against its independently pinned whole
archive. It checks runtime, original/captured inputs and actual producing JAR
before/after the entire cohort. Every original process has owned Linux resource
limits and full diagnostics. ALLCools1.0.8 leaves an internal mpileup Popen
unchecked; a separately successful full execution of that exact immutable-input
mpileup command is required before cohort admission. Full ALLC/contact reports
consume every row and concatenated-gzip trailer, with declared count, line and
decoded-byte capacities. Output checks do not claim independent reconstruction
of every methylation call or authenticate saved execution history.

Scientific output is preserved when the original code emits zero rows, with an
explicit warning. Biological identity, upstream demultiplexing, P061 cell QC and
whole-paper reproduction are not inferred by this mapping operation. A late
invalid cell or report-capacity failure retains partial outputs and never
writes cohort COMPLETED.json. Capacities apply to every declared input/output;
no shorter input list or output prefix is accepted as a completed cohort.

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
The owned-process primitive has a separate informational-probe API and ledger
status. Its normal analysis path continues to reject every nonzero exit.
Cutadapt2.10 minimal reports may validly emit `WARN`; the exact status and
adjacent-base adapter warning are retained in cell metadata and root warnings.

**SKIP3 / exit3 means dependent analysis must be skipped.** Read the prominent
`WARNINGS.md`, `FAILURE.json`, install plan and numbered command logs. Supply
permitted exact offline files, build headers/compiler or supported runtimes and
retry in a new directory. Setup never enables WSL. **FAIL2 / exit2** indicates
invalid paths, changed source/download integrity or an invalid version probe;
there is no completed setup or admitted prefix. Preserve the failed setup while
investigating its cause. Existing outputs are never overwritten.

Manual workflow: `.github/workflows/yap168-execution-validation.yml`. It now
compiles the real project JAR and compares six complete source/Java contexts:
both explicit Bismark tags with one pass, deposited two-pass Bowtie1 and explicit
Methods-based two-pass Bowtie2. De novo software cohorts exercise positive PBAT
and directional mapping, chimeric read recovery, duplicate removal, cis/trans
contacts, full ALLC/CGN outputs and late invalid/capacity refusals. Every BAM
record and non-PG typed tag is compared; raw PG lineage/command paths remain
retained. Coordinate ties are compared as multisets and pre-contact name order
is compared exactly. All six contexts passed. These de novo controls qualify software execution;
biological data and whole-paper reproduction remain separate.

The separate prerequisite setup passed all18 original build/install/version/
import commands and three actual refusal controls in
[run46400535932](https://github.com/robbyjo/OmicsMatic/actions/runs/46400535932),
source `fb06142a67f355db776d8fbef788dff0435d9d45`. It verified37 Cutadapt-environment
and3,727 methylome-environment original wheel payload files. See the
[qualification receipt](literature/bismark-paused-checkpoint/YAP-EXECUTION-PREREQUISITES-20261130.json).
This does not qualify full YAP execution or add catalog credit. Temporary
software-development output is retired after publication; rerun the manual
workflow for fresh diagnostics.
