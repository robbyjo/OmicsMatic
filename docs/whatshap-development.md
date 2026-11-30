# WhatsHap integration development

**Execution-adapter qualification, complete author-recipe review and catalog
admission remain pending.** Runtime setup and native input/output contracts alone add no
tool-family credit and do not phase a user's cohort through OmicsMatic.

The new standalone cohort runner is implemented and under controlled validation:

```text
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.WhatsHapToolsCli --export-setup NEW_SETUP
java -cp omicsmatic-0.4.1.jar org.jlinalg.cli.WhatsHapToolsCli --request REQUEST.json --out NEW_RESULT
```

The public entry point is now wired as `whatshap-tools`, with 99 focused Windows
tests passing, including exact setup-export and failure-routing checks:

```text
java -jar omicsmatic-0.4.1.jar whatshap-tools --help
java -jar omicsmatic-0.4.1.jar whatshap-tools --request REQUEST.json --out NEW_RESULT
```

The standalone scientific controls passed for both editions in run46478546575,
including the confirmed original2.3 CRAM refusal. Public-entry execution is being
qualified separately. `tools/literature/whatshap_dispatch_checkpoint.py` verifies
the exact two dispatch/help insertions and the entire unchanged 200-family
predecessor through its saved dispatcher bytes; it adds no catalog credit.

Setup export performs no installation or analysis. Read `SETUP.txt` and edit
`request-example.json` with the exact edition, complete task/alignment lists,
references, scientific options and capacities. The modes are `PHASE`,
`HAPLOTAG` and `PHASE_AND_HAPLOTAG`; non-applicable option objects must be null.
Every task's inputs are captured and checked before the first external command.
`reference_allele_policy: REQUIRE_MATCH` rejects VCF REF/reference disagreements.
With explicit `REPORT_AND_PRESERVE`, all disagreements are recorded and the
original alleles remain unchanged when passed to WhatsHap; consistency and
biological accuracy at those sites remain unassessed. Complete mismatch-report
capacity is enforced, without truncation. The whole upstream one-read and
PacBio fixtures contain such disagreements, so their strict rejections and
explicit original pass-through contexts are tested separately.
Original read-based phase trusts input GT and retains every VCF sample; haplotag
uses lossless complete decoded-VCF transport with original PySAM BGZF/tabix
creation and native index checks. Read-list labels retain the original phase
0/1 versus haplotag H1/H2 conventions. BAM output and its haplotag list must
preserve and describe the complete input record population. A failure in any
task leaves no completed batch marker. Read-group assumptions are explicit;
default missing-sample zero results remain warnings. Alignment validation
retains and counts the original upstream unmapped fixture's nonzero
MAPQ/start/mate-start annotations without repairing or dropping the record.
Only those flag-specific SAM validation exceptions are allowed; strict reader
mode, CRC checks, header validation and all other record errors remain enforced.
The original and Java-produced complete BAM records, including every auxiliary
tag, are compared independently in the execution controls. The host prerequisite
and original-cohort execution qualification are separate from the unit tests.
The standalone runner's current end-to-end qualification is pending
`.github/workflows/whatshap-cohort-validation.yml`; no family credit is added.

The exact original2.3 haplotag CLI reports a container-header CRC/truncation
error on the whole upstream PacBio CRAM fixture. Original2.4 handles the same
38,094-byte file (SHA256 `06abb4034e71e6a23c65b06c69eb23178c87a91e50d82530fe9060c210191aeb`).
This confirmed source-version discrepancy is retained as a failed complete
cohort, including an earlier successful task; it does not admit a completed
prefix. No package patch, input conversion or automatic version change is
applied. Preserve the error and choose another edition only when the scientific
protocol explicitly permits it. BAM and phase/CRAM contexts have their own
complete original-output comparisons; this is not a universal CRAM guarantee.

The exact original 2.3 and 2.4 runtimes are prepared separately on Linux x86_64
with CPython 3.11.11. That Python/dependency selection is a reproducible supported
runtime, rather than an inferred author environment. All 14 dependency wheels,
the selected original WhatsHap wheel and the complete original release source
are independently pinned. Every original installed wheel payload and release
source file is checked. No system package is installed and setup runs no user
analysis. Both versions passed actual separate setup and whole upstream fixture
execution in [run 46429579494](https://github.com/robbyjo/OmicsMatic/actions/runs/46429579494).

```text
python -B src/main/resources/org/jlinalg/omics/whatshap/prepare_runtime.py --edition 2.4 --out NEW_PRIVATE_RUNTIME --allow-download
```

For an offline setup, use `--offline-archives DIRECTORY` instead of
`--allow-download`; supply every exact named archive in `PROFILES.json`.
Keep local WSL disabled. Missing, forbidden or unqualified prerequisites mean
**SKIP3 / exit 3** and the dependent analysis must be skipped. Supply permitted
offline packages or ask the administrator to allow separate setup. Invalid data,
changed package hashes, process or capacity failures mean **FAIL2 / exit 2** with
no complete result. Read `WARNINGS.md`, `FAILURE.json`, `INSTALL-PLAN.json` and
all original process stdout/stderr. Diagnose in a new output path without
repairing identifiers, dropping external inputs or changing scientific settings.

The original short-genome fixture has no read groups. With default read-group
matching, WhatsHap warns that sample `sample` is absent and returns zero phased
calls. This original outcome is retained; neither the sample name nor its
flags were changed. A separate whole upstream indel fixture gives four phased
calls, and the original haplotag fixture tags all 20 input alignments. Original
zero/warning states never establish biological absence or phasing accuracy.
The first harness incorrectly required a positive result from the RG-less
fixture; failed run 46428986876 remains recorded and is not qualification evidence.

`WhatsHapVariants` implements native Java whole-VCF genotype and literal identity
checks for trusted-genotype phasing. Duplicate sites and encoded missingness
remain intact. Every row, sample, gzip member/trailer and physical EOF is checked
within declared capacities. Phase orientation can change; allele content, ploidy,
sample identities, variant identities and population cannot. Source serialization
differences remain counted explicitly, including `500.0` becoming `500`.
It neither implements the phaser nor proves biological phase or preserves every
non-phasing numerical annotation independently of the original serializer.

`WhatsHapAlignments` adds native whole BAM/index inspection and haplotag
passthrough checks. It checks actual coordinate order, complete mapped populations
per contig against the index, literal sample/read-group metadata, and preservation
of ordered core fields and non-phasing tags. Unmapped legacy phasing tags must
remain unchanged. Mapped HP/PS/PC tags are checked under an explicit secondary and
supplementary assignment policy. Complete local-reference CRAM decoding has a
synthetic positive control and missing/duplicate physical EOF rejection controls;
this does not qualify original WhatsHap execution with CRAM.

Windows compiled all project/test sources and passed 74 focused unit tests with
no failures, errors or skips (12 VCF, 12 alignment, 14 runtime and 36 existing genotype tests).
All four complete original input/output VCF pairs from both releases passed
native checks, including zero outcomes. The packaged Java alignment checks also
passed all four complete BAM input/index/output cases from the original 2.3/2.4
executions: two mapped and tagged reads in each reference case and 20 in each
no-reference case. These checks establish the stated preservation contracts,
not independent biological phasing accuracy.

Linux passed the earlier 48-test VCF checkpoint and original 2.3/2.4 executions
in [run 46431525154](https://github.com/robbyjo/OmicsMatic/actions/runs/46431525154).
The newer [run 46438240721](https://github.com/robbyjo/OmicsMatic/actions/runs/46438240721)
passed all 74 tests on Linux, both original runtimes, all four complete native VCF
and four BAM comparisons, and independent runtime checks before and after the
analyses. Both editions retain the original zero/warning outcome. This qualifies
the stated native components, not a complete execution adapter.

`WhatsHapRuntime` independently checks every selected installed wheel payload
against its original archive and every release source file against the packaged
release manifest. Only top-level pip-rewritten distribution `RECORD` files are
excepted; nested vendored records must retain their original bytes. Archive
members are read completely with CRC checks. The installed layout rejects extra
code and undeclared links, checks exact CPython 3.11.11 venv configuration and
retains the venv interpreter alias when building an invocation. The configuration
contract follows the [original CPython implementation](https://github.com/python/cpython/blob/v3.11.11/Lib/venv/__init__.py).
Complete captured tree, metadata, archive and host executable identities are
rechecked before a bound runtime can be reused. The host standard library,
operating-system loader and shared libraries remain trusted host prerequisites;
this reader does not authenticate a producer or perform scientific analysis.
The revised setup requires a new runtime; do not refresh old bindings. Both
Linux editions independently verified all 4,757 original installed wheel payload
files, including 16 vendored records that the earlier broader exception omitted.
All 431/435 original source files were independently checked in editions 2.3/2.4.

The [source-role audit](literature/whatshap-source-audit/SOURCE-REVIEW.json) checks
all 250 complete frozen primary XML files, including remaining text, table and
attribute contexts. It distinguishes three Methods uses from one supporting
table cell and two bibliography entries. Three detailed reviews are drafts;
they add no catalog credit. Preserve P214's existing raw near-name version2.4
and the null raw fields for P210/P247. P247's Methods explicitly name2.3;
P210's author edition remains unreported. Supplementary author recipes and
whole-paper reproduction remain open.

The 250-paper catalog remains 200 scoped families (37 native, 163 upstream),
2070 reviewed uses and 674 pending uses. Next implement the typed complete-cohort
phase/haplotag runner, finish the author-recipe review, then complete catalog
preservation gates. Do not infer
the unreported P210 version, assign 2.4 to P247 (which names 2.3), or infer the
authors' complete recipes from the function names.
