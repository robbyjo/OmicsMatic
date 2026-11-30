# Bismark and cemba-data/YAP mapping

Use the public commands to inspect the supported operations and export their
separate setup programs:

```text
java -jar omicsmatic-0.4.1.jar bismark-tools --help
java -jar omicsmatic-0.4.1.jar bismark-tools --export-setup NEW_BISMARK_SETUP
java -jar omicsmatic-0.4.1.jar yap168-tools --help
java -jar omicsmatic-0.4.1.jar yap168-tools --example
java -jar omicsmatic-0.4.1.jar yap168-tools --export-setup NEW_YAP_SETUP
```

Setup and analysis are separate actions. Follow the exported setup instructions
and provide every declared reference, read file, exact runtime binding and
capacity in the request. Where installation is permitted, explicitly opt into
the setup program's downloads. Otherwise supply its exact offline prerequisites.
The Java analysis commands never download or install software.

```text
java -jar omicsmatic-0.4.1.jar bismark-tools --request WGBS_REQUEST.json --out NEW_WGBS_OUTPUT
java -jar omicsmatic-0.4.1.jar yap168-tools --request CELL_MAPPING_REQUEST.json --out NEW_YAP_OUTPUT
```

Original upstream mapping runs on Linux. Keep local WSL disabled; use an
authorized Linux host or runner. The native Bismark report audit and supplied
paper-metric criteria are separate operations described in the
[Bismark guide](bismark-tools-development.md). They do not independently map
reads, establish sample provenance or impose a paper's biological QC.

## Scope and source differences

Bismark supports prepared paired directional WGBS and independent single-end
directional/PBAT mapping. Deduplicate each sample before concatenating explicitly
declared same-cell-type replicates, then run original methylation extraction.
The declared first-header policy requires identical ordered SQ/RG records; it
is a supported context, rather than an inferred author setting. Original
preprocessing, reference selection and specimen identity must be supplied.

YAP 1.6.8 starts with the entire declared **already-demultiplexed** cell FASTQ
cohort. It runs both original Cutadapt stages, R1 PBAT/R2 directional mapping,
original MAPQ filtering and per-end Picard removal, then selected original
ALLCools methylome operations. Two-pass mapping uses the source-bound native
read splitter and the whole unmodified original contact module. Contacts consume
the original pre-Picard ends. Literal read names, read-length anchors, Pandas
chromosome inference and GNU-sort keys remain unchanged.

The deposited template selects Bowtie2 2.3.0 for one pass and Bowtie1 1.3.1 for
two passes. The paper Methods instead name Bowtie2 2.3. Select
`DEPOSITED_TEMPLATE` or the explicit two-pass `METHODS_BOWTIE2` alternative.
Supported Bismark 0.20.0/0.20.1 source tags do not identify the authors' unreported
patch versions; the original 0.20.0 tag's banner discrepancy remains recorded.

Demultiplexing/barcode recipes, automatic biological cell QC, broader framework
modes and ALLCools dataset/clustering/DMR roles remain separate. The source
criteria helpers, splitter and report audit do not add extra catalog families.
See the [YAP execution details](yap168-execution-development.md),
[source-role audit](literature/bismark-yap-source-audit/SOURCE-REVIEW.json) and
[qualification](literature/bismark-yap-workflow-validation/QUALIFICATION.json).

## Warnings and recovery

**SKIP3 / exit 3: dependent analysis was skipped.** Exact prerequisites are
missing, forbidden or unqualified on the current platform. Read `WARNINGS.md`
and `FAILURE.json`, supply the pinned offline prerequisites or ask the
administrator to permit separate setup, then use a new output directory.
Cell Ranger/ARC remain excluded and MaxQuant remains skipped/pending.

**FAIL2 / exit 2: no complete cohort result was admitted.** Read the root and
cell/group `WARNINGS.md`, `FAILURE.json`, stack trace and every original process
stdout/stderr ledger. Diagnose the original data, reference/index, runtime
integrity, process failure, numerical problem or complete-cohort capacity. Keep
original inputs and partial outputs. Retry in a new output directory; never
repair identifiers, patch upstream, discard inputs, refresh old identities or
silently change scientific parameters to obtain a passing result.

Original warnings, empty outputs and source differences remain explicit.
Cutadapt's successful `WARN` report is retained. Picard's exact informational
version exit is handled separately; analysis commands still require success.
Qualification compares complete software-control populations, with no claim of
independent methylation-model refitting, biological validation or whole-paper
reproduction. The wider 250-paper implementation goal remains open.
