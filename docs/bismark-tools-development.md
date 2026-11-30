# Bismark integration in development

**Scoped WGBS/single-end execution is qualified; YAP and catalog admission remain pending.** The native Java
component audits existing complete Bismark coverage/genome-wide report cohorts.
It does not execute Bismark or reproduce a paper. Use its explicit class entry
point from a newly built project JAR:

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.BismarkToolsCli --audit-request request.json --out NEW_DIRECTORY
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.BismarkToolsCli --export-setup NEW_DIRECTORY
```

Supply absolute canonical paths and every report pair in this request schema:

```json
{
  "schema_version": 2,
  "reference": {"fasta": "/data/reference.fa", "fai": "/data/reference.fa.fai"},
  "coordinates": {"coverage": "ONE_BASED", "genome_wide": "ONE_BASED"},
  "contexts": "ALL_CX",
  "limits": {
    "report_pairs": 1, "records_per_report": 1000000000,
    "file_bytes": 100000000000, "total_input_bytes": 300000000000,
    "contig_bases": 1000000000
  },
  "report_pairs": [{
    "id": "declared-sample", "bismark_release_tag": "0.16.2",
    "coverage": "/data/sample.bismark.cov.gz",
    "genome_wide": "/data/sample.CX_report.txt.gz"
  }]
}
```

`CG_ONLY` is an explicit alternative to `ALL_CX`; coverage and genome-wide
coordinates independently accept `ONE_BASED` or `ZERO_BASED`. Set capacities
for the entire input cohort. Gzip and plain files are detected from their bytes.
The reference index is checked against the complete original FASTA. Every
eligible genome-wide site, including uncovered zero/zero rows, is required.
Per-site strand and counts must reconcile; identical global totals are
insufficient. Each pair must explicitly name release tag `0.16.2`, `0.20.0` or
`0.20.1`; bare `0.20` is insufficient. The original 0.20 sources additionally
exclude the final reference position from the genome-wide report. Covered calls
at that position are retained and warned as unassessed in reconciliation. This
does not admit any other missing row or a shorter arbitrary prefix.

**Failures and next actions:** exit 2/`FAIL2` means no complete cohort result.
Read `FAILURE.json` and `WARNINGS.md`, correct the original reference/index,
coordinate/context declaration, data or capacity, and use a new output path.
Partial captured files are retained. Never remove samples or repair rows to
make an audit pass. Empty coverage is retained and does not establish biological
absence. No saved-execution authentication is claimed.

Setup exports pinned original package manifests, licence notices and a separate
installer. It never runs during audit. Where installation is permitted, execute
the exported setup command in an authorized Linux x86_64 environment. Missing or
forbidden dependencies yield exit 3/`SKIP3`: skip dependent upstream analysis
and request the exact permitted offline prerequisites. Keep local WSL disabled.
The paper labels `0.20`/`2.3` do not establish exact patches. The deposited YAP
two-pass template names Bowtie1 while its primary Methods name Bowtie2; an
explicit engine decision and two-pass qualification remain necessary.

The mapping adapter is available through the explicit class entry point below.
Full project compilation and 78 focused tests passed on Windows and Linux, with
one optional saved-controls JUnit skip on each. Five separate Linux original
runtime profiles passed ten complete cohorts, thirty group report pairs and
twenty negative cases. These are complete public software controls; donor data,
biological QC and paper reproduction were not qualified.

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.BismarkToolsCli --request MAPPING_REQUEST.json --out NEW_DIRECTORY
```

The separate setup export includes `mapping-request-example.json` (mapping
schema 1, distinct from report-audit schema 2). Declare every sample and lane,
exact runtime versions, same-cell-type replicate groups and whole-cohort
capacities. Groups must partition all samples exactly once. The adapter combines
lanes, deduplicates each sample, then combines explicitly declared replicates
before extraction. It preserves source files and reports missing or forbidden
Linux runtimes as SKIP3. It does not install during analysis or supply the YAP
one-pass/two-pass framework. See the [mapping checkpoint](literature/bismark-paused-checkpoint/MAPPING-CHECKPOINT-20261130.json)
for historical context. See the [current qualification](literature/bismark-paused-checkpoint/MAPPING-QUALIFICATION-20261130.json) for validated scope and remaining work.

Original CpG-file coverage can include non-CG reference calls. Mapping preserves
and validates every raw coverage row and count. It reconciles eligible reference
CpG sites against the complete CpG genome report, and lists the other calls as
unassessed in `GROUPS.json` and prominent `WARNINGS.md` messages. Inspect these
calls before biological interpretation; do not discard or relabel them. The
standalone report audit still requires a strict reference-CG coverage population
when its request declares `CG_ONLY`. The mapping API uses the separate explicit
`ORIGINAL_CPG_FILES` population and keeps the distinction visible.

Qualified source/aligner combinations on Linux x86_64:

| Bismark release tag | Aligner profiles |
| --- | --- |
| `0.16.2` | `bowtie2-2.4.1` |
| `0.20.0` | `bowtie2-2.3.0`, `bowtie-1.3.1` |
| `0.20.1` | `bowtie2-2.3.0`, `bowtie-1.3.1` |

The original `0.20.0` mapper banner says `v0.19.1`; the complete archive identity
is preserved. These explicit combinations do not resolve a paper's unspecified
patch or select an engine for its YAP workflow.

Temporary compiler/control outputs and CI artifacts were removed after
qualification. Source, committed original regression fixtures and workflow
histories remain. Run the committed manual mapping-validation workflow fresh
to regenerate complete original controls; previous temporary artifacts are
intentionally unavailable.
