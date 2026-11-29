# Juicer CPU1.6 workflow

**Validated scope: the complete original CPU1.6 workflow for raw or normalized base-pair maps, with independent Java checks.** See the [qualification and retained proof identities](literature/juicer-workflow-validation/QUALIFICATION.json). The frozen 250-paper objective remains active. Existing native map-resolution QC is documented separately in [juicer-map-resolution.md](juicer-map-resolution.md).

The typed workflow runs the complete unmodified original CPU1.6 source at `f866383d66f780d98de2c1267703b4d3473f6250`, classic BWA0.7.17-r1188, original Juicer Tools1.19.02 and a separate locked Java8 runtime. OmicsMatic itself uses Java21 for these qualified runs and targets Java17 APIs. It creates a fresh whole-reference BWA index, original restriction sites, every original mate-library alignment, duplicate classes and both complete default `.hic` maps, then executes the source's default postprocessing.

```sh
java -jar ACTUAL_PRODUCING_JAR juicer-tools --export-setup NEW_SETUP
```

Follow the exported SETUP.md. Exporting assets installs nothing. The binder checks the complete original runtime and private locale plus named critical host prerequisites; it writes a new binding report and never refreshes an old one. Download/install only where permitted. Missing or forbidden prerequisites produce **SKIP3/exit3**, with the dependent analysis skipped and clear setup instructions.

Choose an explicit operation in the exported request-example.json:

| Operation | Admitted result | Unavailable source normalization |
|---|---|---|
| `FASTQ_TO_RAW_BP_MAPS` | Complete independently checked nonempty raw maps | Retained as FAIL2/unreportable; normalized views and dependent normalized analyses are not admitted |
| `FASTQ_TO_NORMALIZED_BP_MAPS` | Checked raw maps plus available source KR/VC/VC_SQRT/SCALE values on every active local grid | FAIL2/exit2; no complete normalized result |

Both operations execute the same entire original pipeline and retain every supplied read/reference and source output. Select the operation from the scientific method before running. A raw analysis never repairs or relabels an earlier failed normalized attempt. The original10 base-pair grids remain unchanged. HindIII, DpnII and MboI are supported. The original bundled generator rejects NcoI despite the CPU script's ligation label; that failed control is retained, and new NcoI requests are SKIP3 before source analysis. Fragment-delimited maps, DNase/Arima/Sau3AI, historical1.5 and arbitrary filename/stage options need separate qualifications and are skipped explicitly.

```sh
java -Xmx8g -jar ACTUAL_PRODUCING_JAR juicer-tools \
  --request COMPLETE_REQUEST.json --out NEW_ANALYSIS_DIRECTORY
```

Native Java checks inspect every reference/packed-index base, FASTQ/SAM alignment and original read multiplicity, full source motif/fragment coordinate, normal-contact duplicate decision and raw map cell. The `.hic` version8 reader preserves every matrix, sparse/dense short/float block, raw expected-value bit pattern, normalization vector and mask. It supports valid original files written with `pre -n` without treating an absent normalization section as corruption. It never rounds floating counts, fills NaNs, refits normalization or infers a missing original row.

**Read WARNINGS.md, analysis-status.json and every original process log.** Default GPU HiCCUPS is **SKIP3** in this CPU profile. Original Arrowhead may exit successfully with a sparse-map warning and no domains; a source completion banner is not a domain-analysis result. Explicit CPU HiCCUPS, SCALE Arrowhead/dump/Pearsons and compartment interpretation remain pending. The existing native map-resolution component does not establish a paper's strict QC thresholds or reported alignable-pair denominator. Raw maps and available upstream fits do not prove biological mapping optimality, native chimeric/collision interpretation, independent normalization convergence or whole-paper reproduction.

A completed private bundle retains all original inputs, complete source working-graph bytes and logical links, process ledgers and native reports. Retain the identical actual producing JAR and original runtimes. On Windows/Linux, native verification reads the same complete saved data and never reexecutes original Linux software:

```sh
java -Xmx8g -jar ACTUAL_PRODUCING_JAR juicer-tools \
  --verify ANALYSIS_BUNDLE --scratch NEW_VERIFICATION_DIRECTORY
```

Invalid data, integrity/resource failure, empty maps or unavailable **requested** normalization produce **FAIL2/exit2** and no complete result for that operation. Keep all failed evidence. Diagnose the named cause and start a new output directory with the whole original data. Do not modify upstream source, choose a read/reference subset, change scientific settings silently or refresh saved identities to obtain a pass.

The four reviewed Juicer uses distinguish CPU1.6 processing (P101/P195), an unreported pipeline edition (P102), explicit historical1.5 (P109), and the separate Tools1.19.02 downstream commands (P195). This standalone adapter does not establish which unreported commands/builds an author executed or reproduce the authors' complete biological experiments.
