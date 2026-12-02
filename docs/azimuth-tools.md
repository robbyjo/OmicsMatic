# Azimuth: qualified original RNA mapping and native marker membership

The catalog admits one scoped upstream Azimuth family:209 families (38native,
171upstream),2100 reviewed uses/651 pending,228 missing labels. All2100 prior
reviews remain byte-identical. No native-helper or new primary-review credit is
added. Whole-package, author-recipe and biological validation remain open.
See [catalog scope and remaining paper roles](azimuth-catalog.md) and the
[complete six-job qualification](literature/azimuth051-runtime-validation/QUALIFICATION.json).

Use standalone `org.jlinalg.cli.AzimuthToolsCli` for the original RNA workflow
and `org.jlinalg.cli.AzimuthMarkersCli` for native literal marker membership.
The shared root dispatcher is unchanged. Read the
[commands and provider preparation](../tools/literature/azimuth051/README.md).
Original Azimuth0.5.1 atad5929686e005ae91d8452187a3a1d8c0563fdd5 is installed
privately on the authorized native Linux host with R4.6.2,Seurat6.0.1,GSL2.8.
GSL was absent initially; private unmodified setup passed make check and resolved
the original DirichletMultinomial/TFBSTools dependency failure. Shared R/system
libraries remain unchanged; local WSL remains disabled. Setup is not mapping.

All15 selected public reusable reference objects have complete create-only GCS
copies with exact generation-pinned SHA256/MD5/CRC readback:
[mapping/query/panel sources](literature/azimuth051-runtime-validation/REFERENCE-GCS.json),
[Bioconductor annotation sources](literature/azimuth051-runtime-validation/BIOC-REFERENCE-GCS.json),
[complete extracted panels](literature/azimuth051-runtime-validation/MARKER-REFERENCE-GCS.json).
No installed private runtime payload was exported. Keep currently active local
inputs/runtimes; remove verified obsolete generated copies after feature
validation and publication, with a cleanup receipt. Restore an object with
`gcloud storage cp 'gs://BUCKET/OBJECT#GENERATION' NEW_FILE` using the URI and
generation in those receipts, then verify the complete declared SHA256/size.
Do not change generations silently.

All six original whole-query jobs passed, forming three production/fresh-replay
pairs:31021-cell PBMC counts,272867-cell liver counts and31021-cell PBMC trusted
Seurat-object input. Every exported numeric value, axis and label matched in
fresh replay; opaque serialized RDS pointers/timestamps remain separate. Three
complete production bundles passed the identical JAR on Windows. Native audits
scan29251468 score entries,1463720 label/maxima and1696295886 other numeric
entries over669818 query-cell instances. These are public software controls;
classification accuracy and each paper's actual biological recipe remain open.
The explicit original Seurat constructor records21 liver underscore-to-dash
feature changes and proves every numeric slot/cell unchanged. No custom repair
or cell filtering occurs. Mapping-model L1 populations8(PBMC)/9(liver) differ
from portal-marker populations7/8; retain all classes and distinguish snapshots.

Native `ReferenceLabelScores` implements supplied sparse anchor-weight scoring
and first-maximum selection. Its132 independent original R matrix-operator
cases cover4576 score entries plus12 which.max edge cases. That reference
executes Matrix arithmetic (1.7.5 and1.7.6, identical complete fixtures) and base R which.max, not Seurat TransferData or
Azimuth anchor fitting. The native primitive preserves ties, missing label
mass, unnormalized supplied weights and source overflow. Native
`ReferenceMarkerPanel` preserves literal source marker rows and performs exact
case-sensitive membership without enrichment or gene-alias correction.
Neither helper earns an additional native family.

The [complete frozen250-XML census](literature/azimuth051-source-audit/SOURCE-REVIEW.json)
preserves all three already-reviewed roles. P123 uses PBMC annotations plus
markers/studies for manual typing; P187 transfers liver-reference annotations;
P213 uses PBMC L1/L2 classification and separately its L2 marker panel. No paper
establishes an Azimuth edition or exact reference release. P213's Seurat4.4.0
is not an Azimuth version. P083 is background only; P018 angular-coordinate
contexts remain excluded. All existing reviews and raw metadata stay unchanged.
Author QC, label merging/exclusions, downstream proportion/overlap tests and
biological reproduction remain open.

**Warnings and required actions:** missing/forbidden exact provider, prepared
inputs or explicit homology-network permission means **SKIP3/exit3**; skip the
dependent analysis and finish separate permitted preparation. Changed/invalid
input, integrity, process, whole-cohort capacity or numerical failure means
**FAIL2/exit2**, no admitted prefix. Read outer WARNINGS.md/FAILURE.json, original
stderr and all original warnings. Require outer COMPLETED.json and identical-JAR
verification. Resolve the named cause using NEW paths and complete populations.
Never patch namespaces, apply custom value/identifier repairs, downsample cells, reduce
dimensions or switch editions silently. Pre/post homology fingerprints do not
authenticate the original intervening wire read. Java audits exported tables;
it does not independently fit SCT, anchors, gene conversion or UMAP, and the
original method returns no anchor-to-reference label binding. Unexpected
nonfinite final scores/projections withhold completion while their original
bytes/warnings remain retained. Actual study results require their producing JAR.

No release, tag or development literature Pages publication is part of this work.

Feature validation and publication are complete; mandatory final cleanup removed
obsolete software build/test/control copies and inactive reference/download stages,
recovering59620179968 measured bytes on Linux and23454728192 on Windows
(83.1GB combined), in addition to prior intermediate cleanup. See
[Linux cleanup receipt](literature/azimuth051-runtime-validation/LINUX-FEATURE-CLEANUP.json)
and [Windows cleanup receipt](literature/azimuth051-runtime-validation/WINDOWS-FEATURE-CLEANUP.json).
No process was stopped; required R/GSL provider, complete runtime binding, shared
libraries, original study inputs, outer edits and protected files remain intact.
All selected local reference payloads byte-matched exact immutable GCS generations
whose prior full readback was rechecked. No active mapping jobs or obsolete test
bundles remain. Rebuild retained source and restore exact GCS generations to NEW
paths when rerunning public software controls; do not archive disposable outputs.
