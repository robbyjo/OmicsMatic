# WhatsHap integration development

**The execution adapter, native BAM/tag checks, paper-role audit and catalog
admission remain pending.** Runtime setup and native VCF contracts alone add no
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

Windows compiled all project/test sources and passed 48 focused unit tests. All
four complete original input/output VCF pairs from both releases passed native
checks, including zero outcomes. Linux native component validation is being run
by `.github/workflows/whatshap-runtime-validation.yml`.

The 250-paper catalog remains 200 scoped families (37 native, 163 upstream),
2070 reviewed uses and 674 pending uses. Next implement the typed complete-cohort
phase/haplotag runner, independent runtime admission and native whole BAM/tag
contracts; then complete source-role and catalog preservation gates. Do not infer
the unreported P210 version, assign 2.4 to P247 (which names 2.3), or infer the
authors' complete recipes from the function names.
