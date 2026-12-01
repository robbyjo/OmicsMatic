# Cluster-Buster in the fixed 250-paper catalog

The original grouped-motif scanner is available through
`org.jlinalg.cli.ClusterBusterToolsCli`. See [setup and commands](cluster-buster.md)
and the unchanged [Windows/Linux qualification](literature/clusterbuster-workflow-validation/QUALIFICATION.json).
This admits one upstream family, with no separate native-helper credit.

| Paper | Reported use | Available operation and remaining work |
| --- | --- | --- |
| P047, [Nature](https://doi.org/10.1038/s41586-023-06823-w) | Grouped-PWM HMM scans over DMRs; motif occurrences support TF–DMR network edges. | Scan every prepared group together over complete sequences. The paper reports 49,504 PWMs in 8,045 groups. Edition and scan options are unreported; choose them explicitly. Author grouping, DMR preparation and network construction remain separate. |
| P061, [Nature](https://doi.org/10.1038/s41586-023-06805-y) | Grouped-PWM scans over DMRs followed by cisTarget recovery/leading-edge selection. | Original grouped scanner available. Edition and scan options are unreported. NES > 3 belongs to cisTarget enrichment; it is not a reported Cluster-Buster threshold. Recovery, grouping resources and full GRN remain separate. |
| P065, [Nature](https://doi.org/10.1038/s41586-023-06936-2) | TF-MoDISco-derived .cb patterns scanned over all mutational steps/random sequences using `-c 0 -m 3`; motif instances feed overlap merging and random-background thresholds. | Run the original scanner with the reported options and complete prepared inputs. Edition, BEDTools merge arguments and standard-deviation convention are unreported. Do not invent defaults for those downstream steps. |

All 250 original frozen XMLs were replayed for this source census: three papers,
six method paragraphs and eight named mentions, with the other text/attribute
contexts accounted for. Two primary reviews are appended; the existing P061
review and all 2,089 preceding reviews remain exact. No observations or provider
definitions are added. Totals are 205 scoped families (38 native, 167 upstream),
456 named labels, 495 providers, 2,751 observations, 2,091 reviewed uses,
660 pending uses and 230 missing labels. The full 250-paper implementation goal
and complete author recipes remain open.

The selected runtime is the unmodified original source at commit
`06fee8b987dec6c1202073fa4f6532016138b635`. This explicit profile is not an inferred
paper edition. Both Windows and Linux passed 13 complete synthetic comparisons,
all fresh original replays and 19 refusal controls. The large control includes
64 groups, 512 matrices and 128 sequences of 1,001 bases. Both directions of
portable native verification passed. Native tables preserve original printed
precision, first-word identifiers, positional ordinals and omitted no-hit rows.
The HMM runs in the original executable.

**Warnings and required actions:** Prepare the permitted private runtime
separately, then bind its exact executable/build record. Analysis never downloads
or installs. Missing, forbidden or unsupported prerequisites/profile/encoding
produce **SKIP3/exit3**: skip dependent assessment and supply the supported
prerequisite or inputs. Invalid data, integrity, whole-population capacity,
execution, interruption or numerical failure produce **FAIL2/exit2**, with no
completed prefix. Read `WARNINGS.md`, `FAILURE.json`, `PROCESS.json` and original
stderr, diagnose, then retry new output paths. Supply all groups, matrices and
sequences. Do not rename biological identifiers, fill missing hits or retain a
valid prefix of malformed inputs. Preserve the producing JAR with actual studies.

Require `--verify` for saved results. It recomputes the native census/tables
against captured original output; it neither runs the HMM nor authenticates
captured output. `--replay-original` reexecutes the original source over all
groups and byte-compares original output and native files. The upstream project
documents private source installation but supplies no project-wide license file;
this integration redistributes neither its C++ source nor executable and makes
no general license inference. Keep local WSL disabled. Cell Ranger/ARC remain
excluded; MaxQuant remains skipped/pending.

`tools/literature/clusterbuster_workflow_catalog.py` reconstructs the preceding
204-family metadata from already retained transition fixtures. No duplicate
metadata archive is created. A compact inverse delta restores the exact earlier
review ledger; all 1,000 previous checksum members remain accounted for, with
three new proof/coverage/delta members. The frozen source census is replayed in
an explicitly labelled reconstruction of its pre-admission ledger, rather than
changing its code or claiming it read the current expanded ledger. Its numerical
qualification and all 28 bound scientific/shared source identities are unchanged.

The generated literature pages expose current availability separately from
historical implementation notes. Required actions are visible before collapsed
historical notices on desktop and mobile. These two pages remain excluded from
the existing hosted Pages build; repository publication does not claim a live
literature-page deployment.
