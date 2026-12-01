# BOLT-LMM quantitative association workflows

**Qualified for the declared quantitative association profiles.** Both original
providers passed actual packaged execution and replay; Windows verified all
nine complete saved jobs without the original runtimes. The separate
[catalog admission](bolt-lmm-catalog.md) records one upstream family and three
source-role reviews; no whole-paper or whole-package completion is claimed.

The [frozen qualification](literature/bolt-lmm-workflow-validation/QUALIFICATION.json)
records all four successful jobs in
[run46729793662](https://github.com/robbyjo/OmicsMatic/actions/runs/46729793662):
37385 original output rows,26 complete original-table comparisons,43 Linux
packaged commands (15 positive,6 SKIP3,22 FAIL2), three Windows verification
capsules covering all nine jobs, and two explicit Windows analysis skips. Both
numerical nonconvergence controls returned0 from the original program and were
correctly refused by Java. The2.3.4 BGEN control also exercised100 explicit
quantitative covariates, missing/uncertain probabilities and MAF/INFO exclusions;
it did not reconstruct the paper's biological expression PCs.

Run explicitly selected original BOLT-LMM2.1 or2.3.4 quantitative association
jobs from Java, retaining every input, original trace and result row. Each job
declares one phenotype and its genotype/covariate population. A request may
contain every trait, transcript, cohort or sex stratum needed for an analysis.
There is one completion marker for the entire request; a later failure admits
no earlier job prefix.

## Warnings and required actions

**SKIP3 / exit3: analysis skipped.** Supply the exact permitted prerequisite
separately or use the declared supported input profile, then retry a new output
path. Original execution/binding requires Linux x86_64. Keep local WSL disabled.
The2.3.4 MKL prebuilt crashes on tested hosts; explicitly select the unmodified
GNU/OpenBLAS source provider during preparation. Windows supports native saved
verification; it does not acquire or run a substitute association program.

**FAIL2 / exit2: no result admitted.** Inspect `FAILURE.json`, `WARNINGS.md`, each
job's `PROCESS.json`, both original traces and the native ledgers. Correct the
data, integrity, capacity, process or numerical error and retry new paths.
Nonconvergence fails even when the source returns0 or omits a warning. Failed
BOLT models never silently become PLINK regression. Preserve separately
selected fallback analyses with their own provenance.

Missing install permission never triggers an implicit installation. Preparation
is separate from binding, association and verification. The historical2.1
prebuilt requires the approved academic noncommercial use and private retention;
its GPLv3 source does not replace the prebuilt's terms. No binary is bundled.

## Prepare and bind the actual runtime

```text
java -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --export-preparation NEW_PREPARATION
python -B NEW_PREPARATION/prepare_reference_runtime.py --edition 2.3.4 --provider gnu-openblas-source --out NEW_RUNTIME
java -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --bind-runtime /absolute/NEW_RUNTIME/runtime/bolt --build-record /absolute/NEW_RUNTIME/runtime/BUILD.json --out NEW_BINDING
```

Install make, g++, Boost program-options/iostreams development libraries, zlib,
NLopt C/C++ development headers, OpenBLAS and gfortran separately on the
permitted Linux host. On Ubuntu, NLopt requires both `libnlopt-dev` and
`libnlopt-cxx-dev`. The source provider preserves every upstream source byte and
uses explicit Makefile build variables. It records compiler and native-library
identities and does not claim equivalence to the MKL binary.

For the private historical2.1 prebuilt, use `--edition 2.1
--academic-noncommercial` during separate preparation. An existing archive can
be supplied with `--archive`; otherwise preparation downloads the exact pinned
GCS generation. The runtime binding accepts only the declared original-control
providers and libraries. A changed build requires separate qualification, not a
saved fingerprint refresh.

## Declare the complete quantitative job population

Start with the [complete request example](../examples/bioinformatics/bolt-lmm/request.json).
Replace every placeholder with normalized absolute paths and the intended
phenotype/covariate columns. Select the model and calibration for the new
analysis explicitly; the papers do not report all command settings.

| Field | Meaning |
| --- | --- |
| `mode` | Literal original `lmm` default CV/model selection, `lmmInfOnly` infinitesimal association, or `lmmForceNonInf` forced Bayesian mixture. BOLT-REML and logistic models are separate operations. |
| `genotype.chromosomes` | Every ordered BIM/BED pair in the declared cohort, with one FAM sample order. Plain/gzip files are preserved as supplied. |
| `phenotype` | A headered `FID IID` file and one quantitative column. Missing values are the source's `NA` or numeric-9. |
| `covariates` | Explicit categorical and quantitative column lists. For already residualized traits, set `file:null`, both lists empty and `missing_indicators:false`. For RNA QTLs, supply the actual matched LOCO expression-covariate matrix for that job; the wrapper does not estimate it. |
| `exclusions` | Complete participant FID/IID files, SNP exclusion files and optional model-SNP lists. Model SNP selection does not silently discard the other tested variants. |
| `calibration` | Explicit `none` for an infinitesimal job without reference LD, `chip` for source chip-LD calibration, or `reference` with an explicitly selected LD-score file and column. Select suitable ancestry/build/identifier matching; no reference panel is inferred. |
| `dosages` | Files with `SNP CHR BP A1 A0` plus one allele1 dosage per declared FID/IID; dosages0-2 or missing-9. |
| `impute2` | Explicit chromosome/file pairs, FID/IID order and MAF threshold. Records contain5 variant fields plus `p11 p10 p00` for every imputed sample. The original0.95 call-sum threshold, all-imputed-sample INFO and MAF filtering are preserved. |
| `bgen` | Explicit BGEN/sample pairs and MAF/INFO thresholds for2.3.4. The native audit covers zlib/layout2, unphased, diploid8-bit records, including original mean filling for missing genotypes. Other BGEN paths and historical2.1 BGEN are explicit skips. |
| `options` | Recognized literal source parameter names with typed finite values; unknown flags skip. Examples include `pEst`, `varFrac2Est`, `CVfoldsSplit`, `CVfoldsCompute`, `CGtol`, `approxLLtol`, `maxIters`, `maxMissingPerSnp`, `maxMissingPerIndiv`, `maxModelSnps`, `covarMaxLevels` and LOCO window parameters. Omitted options retain the selected edition's original defaults. |

Avoid ambiguous duplicate FAM, phenotype, covariate or imputed sample IDs and
malformed/partially numeric tokens. These fail before execution rather than
silently overwriting or repairing observations. BIM duplicate markers retain
the source's first-occurrence/exclusion decision. The native census preserves
2.1's non-model-SNP contribution to its sample-missingness numerator and2.3.4's
model-SNP-only calculation; the old behavior is never silently corrected.

Input byte/member/file and full-capture output byte/file limits apply to the
request. Decoded bytes, input-row visits, sample/variant/output-row populations
and census/worker time limits apply per job. Native audit byte/row visits include
the complete passes needed to reconstruct masks and frequencies. Output/member
limits are monitored, not hard OS disk/RAM/CPU quotas; provide sufficient Java
heap and space. An exhausted limit cannot turn a partial request into a result.

```text
java -Xmx4g -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --request /absolute/request.json --out NEW_ANALYSIS
java -Xmx4g -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --verify /absolute/NEW_ANALYSIS
java -Xmx4g -cp omicsmatic.jar org.jlinalg.cli.BoltLmmToolsCli --replay-original /absolute/NEW_ANALYSIS --runtime /absolute/NEW_BINDING/runtime-binding.json --out NEW_REPLAY
```

## Read and verify the complete result

Each job retains raw `bed.stats` and optional dosage/IMPUTE2/BGEN tables under
`jobs/job-NNNNN/worker/`. Its native directory contains the complete FAM sample
mask, every input variant and its exclusion/metadata state, every original
output row, and a summary. Nothing is sampled. Raw source numeric tokens remain
separate from native values, including known bad-projected-SNP/zero-score
undefined effects and the editions' different extreme-tail displays.

Saved verification requires the identical producing JAR and recomputes every
captured input mask, variant identity/order, expected output population,
frequency/missingness/INFO value and rounded effect/statistic/probability check.
It also reads the complete solver traces. It does not refit the original mixed
model or cryptographically authenticate execution. Fresh replay reexecutes all
jobs with the permitted provider and compares every association table and native
ledger byte; original timing/PID traces remain separately retained. A host/CPU
change can alter source numerical output, so a failed replay stays unadmitted.

The paper-specific GAM/rank transformations, medication rules, expression-PC
construction, cis windows, sex stratification, METAL combinations and explicit
PLINK fallback remain separate procedures. These workflows do not establish
author-recipe or biological replication. The development evidence and three
primary paper roles are documented in
[BOLT_LMM_WORKFLOW_DEVELOPMENT.md](literature/BOLT_LMM_WORKFLOW_DEVELOPMENT.md).
