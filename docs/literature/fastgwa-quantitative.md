# Quantitative association tests with fastGWA

The `gcta-tools` adapter runs the original GCTA 1.94.1 on a prepared quantitative phenotype. It captures the input files and commands, checks the fitted model and reads each reported genotype frequency back from the matching BED row.

**Choose the model before looking at results.** Use `FASTGWA_MLM` for the mixed model with a sparse genetic relationship matrix (GRM). Use `FASTGWA_LINEAR` for ordinary regression when the design supports independent samples. Keep binary outcomes in the separate `FASTGWA_BINARY` workflow. The command performs no automatic phenotype recoding.

**A successful GCTA process can still be a failed mixed-model analysis.** The [original implementation](https://github.com/jianyangqt/gcta/blob/6da64e9d8be838d01c34efb974e69c72e861f4c2/src/FastFAM.cpp#L883-L903) can switch to linear regression. If this happens, the mixed-model request returns **FAIL2** and retains the raw output for diagnosis. Do not report the fallback table as a mixed-model fit.

## Inputs and invocation

Use an approved [GCTA release](https://github.com/jianyangqt/gcta/releases/tag/v1.94.1) matching the [project's executable checksums](../vignettes/gcta-tools.md). Windows needs the matching `libomp.dll` beside the executable. Keep runtimes outside the repository. The adapter checks the files before starting the executable. If installation is unavailable, skip the dependent analysis.

Save this request as `mixed.json` beside the listed prepared files. Set the runtime path for your installation. Paths are relative to the request file unless absolute.

```json
{
  "schema_version": 1,
  "mode": "RUN",
  "engine": "original",
  "profile": "GCTA-1.94.1",
  "model": "FASTGWA_MLM",
  "runtime": "bin/gcta-win-1.94.1.exe",
  "genotypes": {"bed":"input.bed","bim":"input.bim","fam":"input.fam"},
  "sparse": {"ids":"sparse.grm.id","values":"sparse.grm.sp"},
  "phenotype": "middle",
  "qcovar": "age",
  "covar": "sex",
  "seed": 2026,
  "maf": 0.01,
  "preparation_note": "Simulated families with a quantitative outcome, age and sex.",
  "out": "mixed-output"
}
```

```sh
java -jar omicsmatic.jar gcta-tools --request mixed.json
java -jar omicsmatic.jar gcta-tools --verify mixed-output
```

To request linear regression on a suitable dataset, change `model` to `FASTGWA_LINEAR`, remove `sparse` and `seed`, and choose a new output directory. Specify the actual design and QC in `preparation_note` for each analysis.

* Supply autosomal SNP-major PLINK BED, BIM and FAM files with unique markers and unique family and individual ID pairs. Keep all IDs and allele labels consistent. The workflow checks BIM order, position and alleles against the output.
* Prepare headerless phenotype and optional quantitative and categorical covariates with family and individual IDs in the first two fields. All files must cover the complete sample set. The outcome must vary. Missing values including −9 are rejected. Inspect the design for collinearity and avoid encoding the same covariate twice.
* Supply GRM IDs and the lower triangle of a zero-based sparse GRM for the same people, with every diagonal present and positive. In mixed mode the calibration seed defaults to 2026. Allowed seeds range from 1 to 2,147,483,647.
* Declare `maf` between 0.0001 and 0.49 inclusive. It is passed to GCTA's `--maf`. The original program applies its own variant filters, including its default missingness filter. Review the actual omitted IDs. The adapter checks N and A1 frequency against nonmissing BED calls, allowing for the precision of the printed AF1.
* For large datasets, review the [workflow resource limits](../../src/main/java/org/jlinalg/cli/GctaWorkflowContracts.java) before running. In particular, `maximum_result_rows` defaults to one million and applies to sparse input entries as well as association rows. Use a new output directory for each attempt.

## Read results safely

Require exit 0 and `results_admitted: true` in `analysis-status.json`. Read `WARNINGS.md`, `worker/result.log` and the following files. Captures include input data and identifiers. Keep them private.

| File | What to check |
|---|---|
| `worker/result.fastGWA` | Original CHR, SNP, POS, A1, A2, N, AF1, BETA, SE and P. Effect estimates refer to A1. |
| `model-objects.json` | Fitted model and cohort size, number of rows and all omitted markers. Mixed mode also records printed Vg, Ve, their standard errors, Vp, heritability, its P value and GRAMMAR-Gamma. |
| `worker/analysis-command.json` | Original command and process completion. |

**Review variance warnings before interpretation.** A converged fit can have negative residual variance and heritability above one. The adapter retains the original values, sets `review_variance` and warns explicitly. Inspect relatedness, phenotype and model assumptions.

* **SKIP3** means an input or compatible runtime is unavailable. Restore the exact permitted files or leave the analysis skipped.
* **FAIL2** means no result was admitted. Inspect the original logs, complete sample set, variant identities, fitted model and numeric limits. Correct the cause and retry in a fresh directory. Retain the failed bundle for diagnosis.
* `--verify` checks an existing capture offline. For a new fit, save the following as `replay.json`.

```json
{"schema_version":1,"mode":"REPLAY","analysis":"mixed-output","out":"mixed-replay"}
```

```sh
java -jar omicsmatic.jar gcta-tools --request replay.json
java -jar omicsmatic.jar gcta-tools --verify mixed-replay
```

## Study context and validation

[R039, the age-at-diagnosis GWAS](https://doi.org/10.1038/s41586-025-09542-6), reports a quantitative analysis in SPARK and iPSYCH, with MAF above 1%. SPARK included sex, intellectual disability and ten genetic principal components. iPSYCH used unrelated individuals and included sex and intellectual disability. The paper separately describes binary age-stratified outcomes. It does not specify the exact quantitative executable or all model settings. A GCTA version stated for a different analysis cannot establish them.

The [reproducible check](../../tools/literature/fastgwa_quantitative/verify.py) uses the [official Windows distribution](https://github.com/jianyangqt/gcta/releases/download/v1.94.1/gcta-1.94.1-win-x86_64.tar.gz), Python 3.10+ and NumPy (tested with 2.3.5). Extract the EXE and adjacent DLL together. Use a new private folder. The Java command itself requires no Python installation.

```sh
python tools/literature/fastgwa_quantitative/verify.py --jar omicsmatic.jar --runtime bin/gcta-win-1.94.1.exe --out check
```

The generator created 128 synthetic families of four siblings and 4,096 autosomal markers. The independent original runs, Java captures and new replays had byte-identical association tables within each accepted case. Verification checked the recorded model and complete source table. The linear controls deliberately exercise the software on the same simulated panel. They do not justify an independence assumption for families.

| Control | Rows | Outcome |
|---|---:|---|
| Mixed, MAF 0.01 | 4,096 | Converged with heritability 0.526 |
| Mixed, high family effect | 4,096 | Heritability 1.05198 and negative Ve retained with a warning |
| Linear, MAF 0.13 | 3,703 | Recorded all 393 absent IDs |
| Linear with missing genotypes | 4,095 | N = 508 at the first marker, second marker excluded |
| Weak genetic signal | 4,096 raw | **FAIL2** after GCTA switched models. No admitted table. |
| Unavailable runtime | 0 | **SKIP3** with recovery instructions |

The comparison exercises the Windows executable. Linux quantitative behavior and reproduction of the original cohorts remain unverified. Existing binary-mode controls have separate evidence. See [the GCTA guide](../vignettes/gcta-tools.md).
