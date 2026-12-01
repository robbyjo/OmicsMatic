# BOLT-LMM association workflow development

**IN PROGRESS: the Java association adapter is implemented in source and its
local native tests pass. Actual packaged original execution, replay and Windows
verification are being qualified. No new implementation family, semantic review,
author result or whole-paper completion is admitted by this checkpoint.**

The complete frozen 250-paper XML replay is in
[`bolt-lmm-workflow-development/SOURCE-REPLAY.json`](bolt-lmm-workflow-development/SOURCE-REPLAY.json).
It checks every original XML SHA-256 and every matching paragraph, remaining text
node and attribute. Ten named paragraphs cover three documented uses, one
availability-only paper and one list of alternative prerequisite tools. The
mutable review ledger and published catalog remain unchanged.

| Primary paper | Reported BOLT-LMM role | Edition provenance |
| --- | --- | --- |
| [P116: lupus variant](https://doi.org/10.1038/s41588-025-02398-6) | Sequence-variant association with92 quantitative DAC traits after sex-specific inverse-normal transformation and GAM age adjustment. | 2.1 in the supporting software list; primary Methods near-name edition remains null. |
| [P132: clonal hematopoiesis](https://doi.org/10.1038/s41588-023-01555-z) | Quantitative blood traits and telomere length; additive RNA-abundance associations in blood and three cell populations, including100 LOCO expression PCs. | Unreported. Do not attribute the separate binary logistic analysis or all sQTL work to BOLT. |
| [P136: population-specific quantitative traits](https://doi.org/10.1038/s41588-024-01913-5) | Per-cohort quantitative association without additional covariates after phenotype residualization/normalization. | 2.3.4 in the supporting association paragraph. Nonconvergence has a separately reported unrelated-sample PLINK2 fallback; never change algorithms silently. |

P149 names2.1 in an availability list, which does not supply a supported primary
method-use anchor. P204 lists BOLT-LMM among several available prerequisite
tools; actual use is not established. BOLT-REML is a distinct variance-component
operation and earns no association-adapter credit here.

## Exact distribution intake

[`source-lock.json`](../../src/main/resources/org/jlinalg/omics/bolt-lmm-workflow/source-lock.json)
pins the Broad public GCS object generation, complete archive byte count and
SHA-256, provider CRC32C, executable, licence, bundled native dependencies,
reference tables and original source files. Local intake independently checked
the complete archives against their actual CRC32C and SHA-256; these fingerprints
establish integrity of the observed copies, not independent build authenticity.

| Archive | GCS generation | Bytes | SHA-256 |
| --- | --- | ---: | --- |
| BOLT-LMM_v2.1.tar.gz | 1596566058856546 | 280568459 | 95cc48af1ed802c730633e19589bae2d2bed2d4608a76a4ece0d42a48f0106a6 |
| BOLT-LMM_v2.3.4.tar.gz | 1616260850743488 | 335127900 | d7b587ea1a3cc950084c3cc8bfd9b8a75ca90899ee286261e9ea7a2c7f4c777a |
| BOLT-LMM_v2.1_src.tar.gz | 1596566007606271 | 116196 | c2624beb007fc905a6af4213319f5df8ed900fc32db6fa17de9adec7c84f029f |

Version2.1's source archive is separate (48 source members). Version2.3.4 bundles
49 source members and `lib/libiomp5.so`; pinning only its executable is
insufficient. Both historical sources were inspected. In2.1, P-values underflow
to a displayed zero;2.3.4 adds an extreme-tail display approximation. Their bad
SNP beta handling also differs. The adapter must preserve these states.

The [historical2.1 manual](https://alkesgroup.broadinstitute.org/BOLT-LMM/downloads/old/BOLT-LMM_v2.1_manual.pdf)
distinguishes GPLv3 source from the noncommercial proprietary-MKL prebuilt. The
project's approved academic noncommercial use covers private unmodified use;
preparation requires an explicit acknowledgement. Keep binaries and downloaded
archives out of GitHub. The2.3.4 bundled licence declares GPLv3-or-later and
includes its third-party notice. Preserve each distributed licence unchanged.

## Preparation and development controls

On a permitted Linux x86_64 host, explicitly prepare a private runtime:

```text
python -B tools/literature/bolt_lmm/prepare_reference_runtime.py --edition 2.1 --academic-noncommercial --out NEW
python -B tools/literature/bolt_lmm/prepare_reference_runtime.py --edition 2.3.4 --out NEW
python -B tools/literature/bolt_lmm/prepare_reference_runtime.py --edition 2.3.4 --provider gnu-openblas-source --out NEW
```

`--archive` supplies an existing exact archive; otherwise preparation explicitly
downloads the pinned GCS generation. Only locked executable/licence/library
members are installed. Optional repeated `--reference tables/NAME` selects
locked reference data. No participant examples or bundled WGHS study results
are extracted. The full member table is checked for duplicates, traversal,
symlinks and special files. A successful help probe is preparation only.

`--provider gnu-openblas-source` explicitly selects the original2.3.4 source
with GNU/OpenBLAS instead of its MKL prebuilt. Install make, g++, Boost
program-options/iostreams development libraries, zlib, NLopt C/C++ headers
(`libnlopt-dev` and `libnlopt-cxx-dev` on Ubuntu), OpenBLAS and
gfortran separately on the permitted host. The preparer never implicitly
installs these packages or switches providers. It uses upstream Makefile command
variables, preserves every source byte and records compiler/command identities
and all dynamic-library paths and full fingerprints. It does not claim that a
GNU build is byte-identical or numerically identical to the MKL prebuilt.

**SKIP3 / exit3: skip dependent analysis.** Missing permission, an unsupported
host or missing exact prerequisite requires a permitted Linux x86_64 runtime
and a retry at a new output path. Local Windows is unsupported by these original
binaries. Keep local WSL disabled. No implicit installation or substitute
algorithm is allowed during analysis.

**FAIL2 / exit2: no result is admitted.** Changed content, malformed data,
capacity, numerical or original-process failure requires inspection of
`FAILURE.json`, `WARNINGS.md` and all original traces, correction and a fresh
attempt. A zero process exit must not conceal a nonconvergence warning.

Nine preparation tests cover full-archive/member changes, missing dependencies,
unsafe unselected members, duplicate entries, links, prerequisite refusals and
preservation of existing output paths and the literal original comma-bearing
edition banners. The original-control CI workflow tests both editions on
Ubuntu22.04. Its first Ubuntu24.04 attempt (run46718986183) failed preparation:
the2.1 check incorrectly omitted the banner's comma, and the2.3.4 binary exited
before producing either help trace. The latter's host compatibility is unresolved;
the preparer now saves the actual help process exit/host record even on failure.
No association or adapter credit was admitted by that failed run. On the
corrected run46719510869,2.1 completed all four controls:16374 BED rows plus256
imputed-format rows, with exact common-cell agreement across formats. Its
warnings retain the declared removed participants and chip-LD calibration.
The2.3.4 prebuilt terminated with SIGSEGV(exit-11) before printing either help
trace on Ubuntu22.04 as well. Its unmodified GNU/OpenBLAS source provider is
being tested explicitly; a failed prebuilt never triggers an automatic switch.
The first GNU source-build run46720285556 lacked the separately packaged
`nlopt.hpp` C++ header; it failed before association. The dependency list now
includes `libnlopt-cxx-dev` and the preparer refuses missing required headers
with SKIP3 before compiling. No upstream source was patched.
The cohort controls generate6144 wholly synthetic participants and4096
variants across four chromosomes, and runs each complete cohort in four modes:
infinitesimal, default cross-validation/model selection, forced fixed mixture
and forced cross-validation mixture. Each mode also tests32 equivalent imputed
variants in plain/gzip dosage and IMPUTE2 files with reversed sample order.
Every emitted row and every common cell is compared across the three formats.
Numerical nonconvergence fails admission. Both jobs in
[run46720660790](https://github.com/robbyjo/OmicsMatic/actions/runs/46720660790)
passed at source commit`8a9db2ff8c92d0b09ac459cf4d833090d90a9715`.
The complete downloaded artifacts were checked against every saved table and
trace identity. Both editions supplied actual Bayesian output in all three
mixture cases, including the default CV path. Across both providers, all8 cases,
33260 output rows and6912 common cross-format cells passed. Source2.3.4's49
upstream source files and licence were unchanged by compilation; its compiler
and16 dynamic dependencies are recorded.

[`ORIGINAL-PROVIDERS.json`](bolt-lmm-workflow-development/ORIGINAL-PROVIDERS.json)
retains the complete baseline scope, exact commands/input/output identities,
warnings and compact earlier failures. The two committed
[`original reference fixtures`](../../src/test/resources/org/jlinalg/omics/bolt-lmm/)
retain every source association-table row. These source baselines do not yet
prove independent Java numeric equivalence, packaged execution or a qualified
end-user adapter. The catalog stays at206 scoped families and2094 reviewed
observations; no extra family or semantic-review credit is awarded here.

## Required remaining work

1. Implement typed Java runtime binding, complete quantitative GWAS/molecular-QTL
   job execution, explicit edition/model/covariate/input-format controls, capture,
   full-table audit, saved verification and fresh replay. Treat cohort/trait and
   LOCO expression-covariate construction as explicit inputs. Do not credit the
   existing generic REML overlap as an original BOLT implementation.
2. Exercise actual packaged behavior and prerequisite/integrity/numerical
   refusals on Windows and Linux. Preserve the source2.1 versus2.3.4 tail and
   invalid-SNP semantics. Qualify complete jobs, not selected output prefixes.
3. Admit the three source-bound semantic reviews and one upstream family only
   after complete workflow qualification and full-catalog preservation checks.
   No author biological analysis or unreported command settings are inferred.
4. Publish the validated implementation and clean its disposable test/build
   outputs. Reference tables remain generation-pinned in GCS; retain active
   runtime/source inputs only while required, with exact restore information.

The continuing objective remains implementation across the full250-paper
cohort. This development checkpoint does not change the completed-family count.

## Cleanup after baseline validation and publication

The three complete downloaded archives were rechecked against their exact GCS
generations, SHA-256 and actual CRC32C before removing the local download caches.
The source/control fixtures, compact records and97 original source files needed
for the pending Java workflow were preserved. Exact archive/reference restore
information remains in`INTAKE.json` and the distribution lock; the complete
objects remain in GCS. Eight artifacts belonging only to these four terminal CI
runs were deleted after retaining the full original fixtures and compact
failure records. No runtime binary or participant example was published.

The scoped cleanup removed618603744 logical bytes and measured618672128 bytes
of additional free space on D:. The whole-volume measurement includes unrelated
disk activity. See[`CLEANUP-20261201.json`](bolt-lmm-workflow-development/CLEANUP-20261201.json)
for every removed path, preservation checks and recovery locations.
