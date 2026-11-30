# Mutect2 somatic variant workflows

The current source adds `mutect2-tools` for the original GATK 4.7.0.0 Mutect2 and
FilterMutectCalls programs, optional original read-orientation learning, and
native Java checks. The validation checkpoint records the selected original
software controls and their limits. Native components provide explicit per-allele
criteria, complete VCF/reference checks and indexed-population replay.
Require the latest workflow `COMPLETED.json` and successful saved verification
before using any output from this command. A version probe alone admits no analysis.

Execution uses Linux x86_64, including Linux Java inside WSL. Saved verification
uses the identical actual producing project JAR and supports Windows or Linux.
Only the pinned complete official GATK JAR is accepted; source files and runtime
bytes are not patched. The [official release](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0)
and its Apache-2.0 terms identify the selected distribution.

Export separate setup with `mutect2-tools --export-setup NEW_DIRECTORY`. Reuse
the exact installed GATK JAR and permitted Java17+ runtime. The exported guide
also names the existing installer, archive hashes and offline setup route.
Run `bind_runtime.py --gatk /absolute/gatk.jar --java-home /actual/JDK_HOME
--out /private/NEW_binding` separately. It inventories the whole existing JDK,
external JDK files and linked host libraries and probes loading. It installs
nothing and leaves previous reports untouched, including failures and optional
dangling JDK links. The helper's isolated dependency-listing check supplies the
contained JVM library directories; that diagnostic environment is not an analysis
setting. Setup health does not qualify a somatic model or reproduce a paper.

Copy the packaged `request-example.json`. Declare the complete reference FASTA,
its original FAI/dictionary, every original indexed coordinate-sorted BAM library
and literal tumor/normal sample identities. Multiple BAMs represent technical
libraries of the same declared biological sample. All records are captured and
scanned; every indexed mapped-record population is checked independently. The
total BAM-record capacity applies across the complete supplied cohort. Whole
FASTA/dictionary names, lengths/order and all called reference alleles are checked.
No read groups, names, coordinates or sequence values are repaired.
Actual BGZF BAM bytes are required before constructing a read decoder. SAM/CRAM
are explicitly skipped; no automatic conversion or remote CRAM reference lookup
occurs in this profile. A separately qualified explicit format/reference workflow
is required for those inputs.
Every supplied prior-resource VCF and both output VCFs also receive a complete
reference/record scan and independent ordered per-contig index replay. This is
not an independent proof of every possible subinterval or index-file algorithm.
The variant-record capacity applies separately to each whole resource/output;
set it for the complete supplied resource. Germline prior resources require a
declared finite INFO/AF for every alternate allele; absent or invalid AF is never
repaired. PoN membership does not require or invent population AF.

Modes are paired `TUMOR_NORMAL`, `TUMOR_ONLY`, and single-sample `MITOCHONDRIA`.
The latter two require `normal=null`. A complete original BED or interval-list
file is optional; its format/coordinate convention is not inferred. Germline-AF
VCF, PoN VCF, contamination/segmentation tables and orientation-model learning
are explicit choices. Absent resources remain prominently recorded. A PoN flag
and the negative-log resource `POPAF` field do not supply population allele
frequency. Filtering retains original models and every record; no native TLOD
threshold is substituted for FilterMutectCalls' posterior strategy.

The allowlisted caller/filter options pass as original numeric values or an
explicit original threshold-strategy enum. Mitochondrial mode is supplied before
explicit overrides so original GATK ordering applies; all effective source
warnings remain captured. Java LOGLESS_CACHING PairHMM and JAVA Smith-Waterman
are selected explicitly. The requested JDK compression flags do not establish
a JDK-only backend: HTSJDK can report libdeflate, whose actual message is retained.
Provision resources for the whole cohort; the declared process bounds apply to
each original stage. No science, population or capacity changes automatically.

```sh
java -Xmx3g -jar "$OMICS_JAR" mutect2-tools --request request.json --out /private/NEW_run
java -Xmx3g -jar "$OMICS_JAR" mutect2-tools --verify /private/NEW_run/bundle --scratch /private/NEW_check
```

**SKIP3 / exit3:** missing, forbidden or unqualified exact prerequisites skip the
dependent analysis. Complete the named permitted setup separately, supply exact
offline prerequisites or retain the skip. Where installation is forbidden, ask
the administrator to provide the runtime; analysis never installs software.

**FAIL2 / exit2:** invalid data, changed inputs/runtime, nonfinite critical
annotations, numerical/convergence, process or capacity failure admits no complete
result. Read root/bundle `WARNINGS.md`, `FAILURE.json`, `failure.stacktrace`,
`source-findings.json` and all process stdout/stderr/ledgers. Preserve all original,
raw, partial and failed evidence and use new paths after diagnosis. Do not refresh
saved identities, truncate inputs, relabel samples or convert missing/nonfinite
values to numbers. Zero calls and missing AF are not negative biological findings.
For zero calls, inspect whole-read coverage, the complete reference/target intervals
and declared thresholds. For missing AF, inspect original genotypes/depths/model
diagnostics; missing evidence remains unassessable. Empty declared resources and
all-filtered results carry their own findings. Original orientation-learning
context skips and reported convergence messages remain visible.

Java verifies complete retained variants, source sample identities, all numeric
Float annotations, called REF bases and preservation of original genotypes and
annotations through filtering. Fitted AF is deliberately not replaced by AD/DP
or AD fractions. Extra original filtering annotations remain present. The original
assembly, likelihood, genotype, contamination and filtering fits are not independently
reimplemented. Saved verification checks retained bytes and selected contracts,
not execution authenticity, host admission or biological accuracy.

`SomaticPaperCriteria` provides separately scoped supplied-evidence predicates.
P042 retains the literal inclusive tumor VAF <=5%, alternate-read/MQ/PoN-AF bounds;
the source does not establish the exact MQ summary or caller reconciliation.
P137 reports4.1.4.1, targeted BED and matched muscle normal before separate Platypus
multiregion calling. P144 reports mitochondrial mode with an unreported edition,
strict tumor >5%/normal <1% heteroplasmy, inclusive strand-read counts and a separate
in-house caller intersection. Its native nucleotide-site mask requires an explicit
one-based coordinate and independently supplied intersection; indel-overlap,
circular-realignment and in-house-caller models are not inferred. Missing evidence
stays `UNASSESSABLE`; every criterion remains visible and original calls are not
dropped or relabelled. A zero-depth AD fraction is explicitly unavailable.

The complete 250-paper source audit retains the existing P042 review unchanged
and prepares two additional reviews. GATK4.7 software controls do not establish
historical4.0/4.1.4.1 parity, author-input execution or whole-paper reproduction.
The overall 250-paper goal remains active.
