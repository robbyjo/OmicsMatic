# Popcorn cross-population GWAS workflows

The source build adds `popcorn-tools`: original two-population LD covariance-score
generation from PLINK reference panels, fitting from those scores or existing
ten-column scores, and complete saved-input replay. Select genetic-effect or
genetic-impact correlation explicitly. Both stages use the declared mode.

**Upstream warnings and required action.** missing or forbidden prerequisites return
**SKIP3**, skipping dependent analysis. Supply the named input or install the
permitted software in a separate private runtime, then create a **new** binding
and capture. Changed bytes, failed data/model checks, cancellation or exhausted
capacities return **FAIL2** and admit no complete result. Preserve every attempt;
inspect `FAILURE.json`, `WORKER-FAILURE.json`, all original logs and the named
input/output audits. Correct the cause and retry new paths. Commands install
nothing. A runtime binding alone admits no analysis.

Use Java 17 or newer. Upstream execution and replay require Linux x86_64 Java;
use an authorized Linux host where available. Native Java scoring and the
regression API also run on Windows. These commands are in the current source build; this change does
not publish a release binary.

```sh
java -jar omicsmatic-0.4.1.jar popcorn-tools --profiles
java -jar omicsmatic-0.4.1.jar popcorn-tools --example binding > binding.json
java -jar omicsmatic-0.4.1.jar popcorn-tools --example compute-fit > analysis.json
# Replace every illustrative path, provenance statement, setting and capacity.
java -jar omicsmatic-0.4.1.jar popcorn-tools --bind binding.json --out NEW_BINDING
java -jar omicsmatic-0.4.1.jar popcorn-tools --request analysis.json --out NEW_CAPTURE
java -jar omicsmatic-0.4.1.jar popcorn-tools --verify NEW_CAPTURE --scratch NEW_REPLAY
```

Examples for `compute` and `fit` are also available. A compute request supplies
two PLINK prefixes and no summary files; fit supplies one precomputed score
file and two summaries; compute-fit supplies both panels and both summaries.
No shell command, extra arbitrary upstream flags or implicit input search is
accepted. Inspect stderr warnings even when the exit code is zero. Require a
completed capture **and** a successful fresh replay using its exact retained
producing JAR and unchanged bound runtime.

## Java scoring on Windows and Linux

With Java 17 or newer, generate a request, edit it and use a new output
directory for each run. The native score engine needs neither Python nor a
runtime binding. Existing requests without an engine keep the original route.

```sh
java -jar omicsmatic-0.4.1.jar popcorn-tools --example native > scores.json
# Edit scores.json as described below. Save it in UTF-8.
java -jar omicsmatic-0.4.1.jar popcorn-tools --engine native --request scores.json --out scores-run
java -jar omicsmatic-0.4.1.jar popcorn-tools --engine native --verify scores-run --scratch scores-replay
```

1. Replace `references` with two absolute PLINK prefixes, without filename
   extensions. Supply a single positive numeric chromosome per run. Record
   the populations, genome build and QC in `preparation`. Select a pinned
   `profile` and choose `genetic-impact` or `genetic-effect`.
2. Set `maf` for strict, two-sided filtering in both panels. Set `extract`
   to an absolute path with one ID per line or leave it null. Optional
   `from_bp` and `to_bp` must be supplied together. **Range warning**
   The original frequency pass drops the last index at or below the upper
   endpoint in each panel, even if that endpoint falls between variants.
   Selection also requires BP strictly above the lower endpoint.
3. Choose a positive `window_size` in `KBP` or retained `SNP` indices.
   Both radii include the boundary. Increase `store_snps` if the chosen
   window would overrun the original rolling buffer. The native reader
   streams rows and requires no read batch setting.
4. Leave `use_bias` false for the source finite-sample corrections. Setting
   it true requests uncorrected products. For impact scores only,
   `h2weight: true` reads one tab-delimited, headerless `.h2weight` file
   per prefix with the same IDs in BIM order and nonnegative weights.
   Missing weights (empty, NA, NaN, nan, N/A) remove the marker. Both
   retained means must be positive. Effect scores instead weight each
   neighbor by its heterozygosity divided by the panel mean. Cross weights
   use the geometric mean of the two normalized neighbor weights.
5. Review `WARNINGS.md`, `AUDIT.json` and `SENSITIVITY.tsv` before using
   `scores.tsv`. Require `COMPLETED.json` and a successful independent
   replay. Retain the request, JAR and original inputs at their recorded
   locations. Replay recomputes all values and compares the saved files,
   including the complete input hashes. A missing prerequisite yields
   **SKIP3**. Supply the named files and try again. **FAIL2** indicates
   invalid data, changed files or a failed run. Correct the cause before
   retrying. Never fit from incomplete output.

The API is `org.jlinalg.genetics.PopcornLdScores.compute`. It accepts
3 to 1,000,000 samples per panel and uses integer bit-plane dot products
over the active window. Both panels need increasing unique positions and
matching coordinates for every shared ID, even if later filtered.
Multi-base alleles are excluded. Use distinct A/C/G/T alleles and
consistent case. Reversed orientations change the second frequency and
the sign of the corresponding cross-panel correlations. A/T and C/G
palindromes require a unique orientation within a strict 0.1 frequency
difference. Sites consistent with both orientations cancel.

### Missing calls and sensitivity to rounding

The two [1.0](https://github.com/brielin/Popcorn/blob/3c21c41fd2cf0ca51305526dbbefb6b5995c0209/popcorn/compute.py)
and [1.1](https://github.com/brielin/Popcorn/blob/20a29e8cb9c43fe88de8e903537eb874d52f38b3/popcorn/compute.py)
score algorithms use different normalizations within and across panels.
Within-panel scores use mean-imputed genotypes with full-sample standard
deviations. Cross-panel standardization uses called genotypes before
zeroing missing values and dividing dot products by full panel size.
The initial block includes all retained markers in the first marker's
window. Its cross diagonal uses the product of call fractions. Later
diagonals are exactly one before weighting.

**Exact zero products can change adjusted cross scores.** For cross product
`u` the correction subtracts `sign(u) * (1 - abs(u)) / sqrt((N1-2)*(N2-2))`.
Java computes the centered numerator with integer arithmetic and assigns
zero correction at exact zero. A floating-point BLAS implementation may
give a tiny positive or negative result instead. For each focal marker,
`SENSITIVITY.tsv` counts zero pairs and sums their cross weights divided
by that denominator, bounding the contribution from those sign choices.
This bound is zero for uncorrected scores. It is neither an uncertainty
estimate nor a guarantee of exact source agreement. If matching a
particular original run matters, compare all flagged rows with that
runtime and retain its original scores for the fit.

Use the original `fit` request for summary harmonization and fitting, with
`score_file` set to the absolute path of the verified ten-column output.
Describe the engine, options, panel and scope honestly in `score_provenance`.
Never infer the model from numeric scores or fit a one-chromosome control
as a genome-wide analysis.

### Current paper scope

| Article | What the authors reported |
| --- | --- |
| [P035](https://pmc.ncbi.nlm.nih.gov/articles/PMC12779569/) | Genetic-impact correlations for psychiatric traits across ancestries, including alternative African reference panels. |
| [P150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) | Popcorn 1.0 genetic-effect correlation, MAF above 0.01 and precomputed European and East Asian scores. The precise source commit is unspecified. |
| [P199](https://pmc.ncbi.nlm.nih.gov/articles/PMC12739644/) | Computation followed by fitting and a separate zero-null test. Check the paper's resampling description against the software jackknife. |
| [R037](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) | Both effect and impact correlation for Taiwanese and UK Biobank analyses. The reported LDSC references do not identify the Popcorn panels. |

### Validation and reproduction

The [comparison record](literature/popcorn-native/RESULTS.json) covers 12
controls against the unmodified score classes on Windows. The two JARs
agreed on 183,344 rows per package. All identifiers, alleles, positions,
frequencies and within-panel scores matched the source within 1e-9.
**14,421 adjusted cross scores differed by more than 1e-9.** All were
within the per-marker zero-sign bounds. The greatest absolute difference
was 0.03013 or less. All uncorrected scores and cross scores outside the
zero-product cases matched within the tolerance. These are software
comparisons, without access to the original study cohorts.

For independent validation, use Python 3.11 with the versions below and
`six==1.17.0`. Place each original `compute.py` in its own
`sources/<profile>/` directory. Place the six [upstream test files](https://github.com/brielin/Popcorn/tree/20a29e8cb9c43fe88de8e903537eb874d52f38b3/test)
with prefixes `EUR_ref` and `EAS_ref` in `test-panels`. Verify the SHA-256
values in the comparison record. Run from the checkout root, with
single-threaded BLAS for the references. Reuse the reference directory
for a second JAR with a different hash.

```sh
python tools/literature/compare_popcorn_native.py --sources sources --panels test-panels --out comparison
python tools/literature/compare_popcorn_native.py --out comparison --jar build/cli/omicsmatic-0.4.1.jar
```

## Original versions and runtime setup

| Profile | Original revision | Version interpretation |
| --- | --- | --- |
| `Popcorn-1.0-3c21c41f` | `3c21c41fd2cf0ca51305526dbbefb6b5995c0209` | Python3 port with CLI banner 1.0; not proof of an author's exact revision |
| `Popcorn-1.1-20a29e8c` | `20a29e8cb9c43fe88de8e903537eb874d52f38b3` | CLI banner 1.1; package VERSION still says 1.0.0 |

Sources: [official repository](https://github.com/brielin/Popcorn),
[1.0 source](https://github.com/brielin/Popcorn/tree/3c21c41fd2cf0ca51305526dbbefb6b5995c0209),
[1.1 source](https://github.com/brielin/Popcorn/tree/20a29e8cb9c43fe88de8e903537eb874d52f38b3).
The original CLI declares GNU GPL v3. Retain the original notices. The Java
regression source credits Brielin C Brown and declares GPL-3.0-or-later.
Upstream sources, installed runtimes and raw upstream traces are kept private
by this project's evidence workflow.

Prepare a separate Python **3.11** virtual environment. The profiled numerical
stack is NumPy 1.23.5, SciPy 1.10.1, pandas 2.1.4, statsmodels 0.14.1,
PySnpTools 0.5.13, bottleneck 1.3.7, bed-reader 1.0.6 and h5py 3.8.0. Install
their required dependencies too. PySnpTools 0.5.13 has no compatible binary
wheel in the inspected index: build its unmodified official source archive
using its build requirements when the environment permits. A binary-only pip
download fails; this is retained in the private setup evidence. Do not modify
scientific source to bypass incompatibilities. If installation is prohibited
or unavailable, skip the dependent analysis and resolve the named prerequisite.

The binding's `source` directory must be an exact **non-test source view**:
copy only the relative files listed in the selected packaged `source_files`
profile, preserving their bytes. It includes the original README, setup,
requirements and Python files; do not point it at a full checkout containing
extra Git metadata or upstream test data. The binder checks every source-file
hash, exact package versions, imported native libraries, declared runtime
roots, standard library and dynamic dependency closure. Use an explicit private
Python executable, complete runtime roots and any actual `library_path`.
Imports disable user site packages and bytecode writing. No scientific source
is patched. Keep all effective inventory roots **and symlink targets** for replay.

## Inputs, models and retained source behavior

Reference computation requires one chromosome, strictly increasing distinct
positions, unique SNP IDs, and shared SNPs in the same order and coordinates
in both panels. The original independently sorts panel indices and scans
windows without chromosome separation; the adapter refuses data that would
silently violate those assumptions. It does not reorder panels or repair
identifiers. BIM metadata must be tab-delimited, FAM must have six columns and
unique FID/IID pairs, and the SNP-major BED must have the complete expected
byte count. Actual ancestry, build, relatedness and reference preparation
remain the caller's responsibility. Multi-chromosome precomputed scores can
be fitted with their original total M and documented preparation.

The original two-population score format has **no header**, with these columns:

```text
chr  pos  id  a1  a2  af1  af2  score1  score2  scoreX
```

The delimiter is a tab. Precomputed numeric values cannot establish whether
scores represent effect or impact correlation: provide honest explicit mode
and source provenance. The original reads PLINK dosages with `count_A1=False`
(A2 counts), despite a different AF description in its README. Original
within-population normalization and PySnpTools cross-population Unit
normalization differ with missing genotypes; the workflow preserves both.

Summary statistics are original tab-delimited files. Original ID precedence
is `rsid`, then `SNP`, then chromosome/position construction; allele columns
are `a1/a2` or `A1/A2`; the frequency column actually read is lowercase `af`.
`N` is required. Effects use `beta` and `SE` first, then signed `Z`, then `OR`
and `p-value`. In the inspected original 1.0 parser, Z-only input can fail
because it requests absent beta/SE columns during missing-value filtering;
1.1 changes this behavior. Original coordinate-ID formatting and lowercase
allele paths also have source-specific limitations. Such failures remain
visible; the adapter does not silently repair data or substitute a parser.

Both scores and summaries use original strict MAF filtering and original
allele/frequency alignment. `M` is the **full score-file row count before
summary merging and fit filtering**, and stays fixed in deleted-block fits.
The options expose KBP/SNP windows, source read/store buffers, optional bias,
extract/range selection and explicit h2 weighting. Genetic-effect plus h2weight
is refused because upstream prioritizes one weight branch; choose the actual
intended model explicitly. Keep enough buffer for the selected window. A
source 1.0 buffer error is a failed attempt, never an admitted partial score.

Regression fits WLS with intercepts and the original statsmodels pseudoinverse
cutoff. Correlation is not constrained to [-1,1]; out-of-range values remain
unchanged with a warning. Original MLE is separately selectable. Original
1.1 rejects nonpositive full-fit heritability; original 1.0 can emit invalid
estimates. Nonpositive/nonfinite fitted heritabilities or requested undefined
uncertainty retain the raw output and fail complete scientific admission.
Explicitly disabling jackknife admits point estimates only, with the original
NaN SE/Z/P and a prominent warning.

The original adaptive block jackknife uses 10–200 blocks and pseudovalues
`nb * deleted - (nb - 1) * full`. NaNs are masked according to original rules;
no conventional-sign or bootstrap replacement occurs. The reported correlation
Z is **(1 − rho) / SE**, testing rho = 1, with original `1 - chi2.cdf` rounding.
Any separately derived rho = 0 test must be labelled separately. Never clip
estimates or change the null to match an expected result.

The workflow does not infer single-population fits, sample overlap, liability
conversion, hidden region-fit behavior, likelihood plots, author reference
files or exact paper recipes. An external region analysis needs its actual
selected score rows and M documented; a global fit is not a local estimator.

## Native Java method and evidence

`org.jlinalg.genetics.PopcornRegression.fit` implements the original complete
aligned-row WLS and block-jackknife numerical stage using a caller-owned
compute backend. It does not calculate reference scores or harmonize files.
The upstream workflow automatically checks this Java stage against every
aligned original default-regression result, including point/deleted/pseudo
estimates and standard errors. Near-zero errors make Z numerically unstable;
the documented Z/P comparison threshold is SE above 1e-10. Original outputs
are always retained. Native inputs and result arrays are checked/defensively
copied; cancellation is propagated. Capacities do not reserve JVM memory.

Every capture retains input hashes and bytes, preparation/provenance, original
source profile, runtime seal, process ownership/limits, original logs, full
scores, aligned rows, fitted results and jackknife populations where requested.
Fresh replay uses captured inputs, reruns the original source and compares all
canonical rows. Extra or changed saved files fail verification. Keep the exact
producing JAR, binding, inputs and evidence; never refresh historical seals.

The [historical audit](literature/popcorn-source-audit/ROLES.json) covers its earlier
five paper roles and 25 primary-text contexts, including the newly recovered
uppercase P112 observation, P105 mode ambiguity and P199 null/resampling
differences. Supplementary-method completeness and whole-paper reproduction
remain open. Qualification and publication receipts are recorded separately
under `docs/literature/popcorn-validation/`; the overall 250-paper goal remains active.
