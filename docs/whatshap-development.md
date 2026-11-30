# WhatsHap integration development

**The execution adapter, Linux alignment qualification, paper-role audit and catalog
admission remain pending.** Runtime setup and native input/output contracts alone add no
tool-family credit and do not phase a user's cohort through OmicsMatic.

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
The workflow now includes the 12 new alignment tests; Linux qualification of
that addition remains pending. This is a development checkpoint, not an admitted
complete execution adapter.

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
The revised setup requires a new runtime; do not refresh old bindings. Linux
runtime-verifier execution is pending this checkpoint's controlled validation.

The 250-paper catalog remains 200 scoped families (37 native, 163 upstream),
2070 reviewed uses and 674 pending uses. Next implement the typed complete-cohort
phase/haplotag runner and independent runtime admission, finish Linux alignment
qualification, then complete source-role and catalog preservation gates. Do not infer
the unreported P210 version, assign 2.4 to P247 (which names 2.3), or infer the
authors' complete recipes from the function names.
