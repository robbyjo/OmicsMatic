# BOLT-LMM catalog scope

The qualified original BOLT-LMM quantitative association workflow replaces the
previous generic mixed-model overlap with **one upstream tool family**. Native
Java input, metadata, numeric and solver audits earn no additional family credit.
See the [workflow guide](bolt-lmm-workflows.md),
[frozen qualification](literature/bolt-lmm-workflow-validation/QUALIFICATION.json)
and [complete source census](literature/bolt-lmm-workflow-development/SOURCE-REPLAY.json).

| Paper | Reported use | Runtime and remaining work |
| --- | --- | --- |
| [P116](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695626/) | BOLT-LMM associates sequence variants with 92 DAC quantitative traits. Supporting software lists report 2.1. | The qualified private 2.1 prebuilt is available for permitted academic noncommercial use. Prepare the stated sex-specific inverse-normal transformation and age GAM separately. Exact flags, priors and author inputs remain unreported. |
| [P132](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703693/) | Quantitative hematological traits and leukocyte telomere length; additive transcript-abundance association in blood (17,848), T cells (822), B cells (758) and monocytes (899), with sequencing/demographic/cell-count factors and 100 LOCO expression PCs. | Edition and flags are unreported. Explicitly choose a qualified edition for new analyses. The synthetic 100-covariate control verifies the interface; construct the actual LOCO expression PCs separately. Gene-specific 1 Mb cis selection, barcode-CH logistic testing, public eQTL/sQTL screening, STAR/kallisto preparation and meta-analysis remain separate. The text does not establish that BOLT performed every splicing analysis. |
| [P136](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525193/) | Per-cohort quantitative association with BOLT-LMM 2.3.4 after phenotype QC, medication corrections, covariate residualization and rank normalization, with no additional BOLT covariates. | Explicitly select the qualified GNU/OpenBLAS source provider. Exact priors/flags remain unreported. Preserve nonconvergent BOLT attempts and explicitly run the separately reported PLINK2 regression fallback after excluding PI_HAT > 0.25 related participants. Sex-specific X analysis, METAL combination and post-meta MAF/heterogeneity filters remain separate. |

All three original primary near-name version fields remain **null**. The semantic
2.1 attribution for P116 comes from supporting paragraphs 45/51; P136's 2.3.4
comes from paragraph 34. Neither replaces the extracted raw primary anchor.
P132's edition stays unreported. P149 only lists availability and P204 lists
alternative prerequisites: neither earns a primary-use observation or review.
BOLT-REML remains distinct.

Admission preserves all 2,094 earlier reviews and unrelated providers and uses.
The frozen cohort remains **250 papers, 456 labels, 495 providers and 2,751
observations**. The resulting catalog has **207 scoped families (38 native, 169
upstream), 2,097 reviewed uses, 654 pending reviews and 230 missing labels**.
Six labels retain method-overlap status. The missing-label count stays unchanged
because BOLT-LMM previously had method overlap. The full implementation goal
remains open.

The frozen workflow qualification covers nine complete original jobs, 37,385
output rows, 26 complete original table comparisons and fresh original replay.
The 43 packaged Linux commands include 15 positive executions, six SKIP3 checks
and 22 FAIL2 checks. Windows verified all nine saved Linux jobs using the
identical producing JAR without either original runtime. These controls qualify
the declared quantitative profile; they do not authenticate an author's binary,
reconstruct author recipes, independently refit the mixed model in Java, or
establish biological replication.

**Warnings and required actions:** prepare and bind the exact permitted Linux
runtime separately using the assembled producing JAR. Analysis never downloads
or installs. Select `gnu-openblas-source` for 2.3.4: its MKL prebuilt crashed on
Ubuntu 22.04, and no silent provider fallback occurs. The 2.1 private prebuilt
requires its academic noncommercial acknowledgement. Windows supports saved
native verification; original execution requires qualified Linux.

Missing, forbidden or unsupported prerequisites, editions or profiles produce
**SKIP3/exit 3**: skip dependent analysis and supply the exact qualified
prerequisite. Invalid data, integrity, capacity, process or numerical failures
produce **FAIL2/exit 2** and no completed prefix. Original numerical failure can
return zero and still fail Java auditing. Read `WARNINGS.md`, `FAILURE.json`,
`PROCESS.json`, complete source traces and native diagnostic tables; correct the
cause and retry new paths. There is no automatic PLINK fallback.

Declare all jobs, options, capacities and diagnostic policy explicitly. Keep the
identical producing JAR with actual studies. `--verify` audits complete captured
inputs and tables without authenticating C++ execution; `--replay-original`
executes every original job again. No local WSL is created or enabled. Cell
Ranger/ARC remain excluded and MaxQuant remains skipped/pending.

The exact predecessor is reconstructed without another metadata archive.
Literature HTML reports remain source-only and excluded from hosted Pages.
