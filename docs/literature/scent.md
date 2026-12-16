# SCENT for human expression and accessibility matrices

[Sheth et al., Nature Genetics, P153](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447104/) used [SCENT 1.0.0](https://github.com/immunogenomics/SCENT/tree/ecc9b21104ab0794d461de7773a2863ae699b872) in a single-cell benchmark. This command follows the released BMMC5 statistical models for supplied candidate pairs within each cell type. The input here is prepared counts and cell metadata. It assumes prior cell QC and candidate selection. It performs no sequence processing, interval construction, assignment of causal effects or downstream benchmark comparisons.

## Warnings and required actions

- **Exit 3 (SKIP3)** means a required file, Rscript, SCENT 1.0.0 or a dependency is unavailable. Restore the files or install the pinned R environment where permitted. Otherwise skip fitting. Native scoring can still use complete final bootstrap draws.
- **Exit 2 (FAIL2)** covers malformed input, invalid configuration, provider failure, no estimable models after a numerical failure, or disagreement between R and Java probabilities. Check stderr and `WARNINGS.md`, verify inputs and R setup, and retry with a fresh output path. For long jobs increase `--timeout` in seconds (default 86400).
- **Check exclusions even after success.** Read `analysis-status.json`, `audit.tsv`, `WARNINGS.md` when present and the R diagnostics in `provider.log`. If every pair is ineligible, the scores table has a header only. The FDR family comprises scored pairs in each cell type in that invocation. Supply a complete family before using adjusted values. Missing or excluded tests cannot be interpreted as null associations.
- **Numerical interpretation.** The signed score combines association direction and bootstrap evidence. The smallest attainable bootstrap probability is twice the reciprocal of the last round size. A seed controls the serial resampling order. Historical randomness, previous model reuse and cohort results are unverified.

## Fit the benchmark model

```sh
java -jar omicsmatic-0.4.1.jar scent fit --cells cells.tsv --rna rna.tsv --atac atac.tsv --pairs pairs.tsv --rscript /path/to/Rscript --seed 439 --keep-draws true --out fitted
```

Supply headered TSV files (optionally gzip-compressed). Use exact identifiers with no surrounding spaces. Use complete nonnegative integer counts. The paired matrices must cover exactly the same unique cells as the metadata. Make repeated barcodes unique across donors before input.

| Option | Columns and interpretation |
| --- | --- |
| `--cells` | `cell`, `cell_type`, `nUMI`, `nMito`. Use the whole-library RNA total and mitochondrial count prior to subsetting. Require positive nUMI and nMito ≤ nUMI. |
| `--rna` | `gene` followed by one column per cell. Supply the expression counts. |
| `--atac` | `peak` followed by one column per cell. A value above zero becomes one. |
| `--pairs` | `cell_type`, `gene`, `peak`. One row per requested test. Each identifier must exist in the matching table. |

The loader orders cell columns by ID and processes pairs in file order. The R fit holds the requested feature rows as dense tables. Check memory and temporary storage for large inputs. Only cells in the requested type enter the pair's model. The two technical covariates are the natural logarithm of nUMI and nMito divided by nUMI. The latter is a fraction despite the original name `percent.mito`.

The [first study notebook](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/BMMC/SCENT/BMMC5.B.500.250204.ipynb) uses a Poisson log-link model with binary accessibility and both covariates. Each of the RNA and accessibility positive fractions must exceed 5%. The command also excludes constant accessibility and reports any unusable estimates. It calls the package's [Poisson and basic bootstrap functions](https://github.com/immunogenomics/SCENT/blob/ecc9b21104ab0794d461de7773a2863ae699b872/R/SCENTfunctions.R#L7-L40). Independent row resampling starts at 100 draws and advances to 500 when the bootstrap probability is below 0.1. It advances to [2,500](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/BMMC/SCENT/BMMC5.B.2500.250324.ipynb) below 0.05 and [25,000](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/BMMC/SCENT/BMMC5.B.25000.250329.reuse.ipynb) below 0.01. Each round replaces the preceding draws. The default cap is 25,000. For intermediate screening set `--max-resamples 500` or `--max-resamples 2500`. The upstream generic algorithm also has a 50,000 round. This command follows the BMMC5 series and computes each eligible score from the supplied data. The default seed is 1.

## Native rescoring

```sh
java -jar omicsmatic-0.4.1.jar scent score --draws fitted/draws.tsv --out checked
```

Supply `cell_type`, `gene`, `peak`, observed `beta`, one-based `replicate` and `boot_beta`. Use complete finite final-round draws in ascending replicate order for each pair. At least two are required. Java counts the nonpositive values of twice the observed estimate minus each bootstrap estimate, doubles the smaller tail fraction and applies SCENT's finite-resolution floor. During fitting Java checks every probability against R before publishing. Set `--keep-draws true` to retain estimates for later rescoring (default false).

`scores.tsv` reports the model coefficient, standard error, Wald statistic and probability, final draw count, basic bootstrap probability, signed negative base-ten log probability, Benjamini–Hochberg FDR and family size. The negative sign applies only for a negative coefficient. Native rescoring marks unavailable model diagnostics as NA.

## Reproduce the checks

Use the [original release archive](https://codeload.github.com/immunogenomics/SCENT/tar.gz/ecc9b21104ab0794d461de7773a2863ae699b872) with SHA-256 `8dcb0e0d66810ed0e7a8fb5bf7513c5e81be3bf0d4d88ef8f2738551f26e495f`. Inside an isolated R library, install any missing imports from its DESCRIPTION, then install the archive locally using `install.packages("SCENT-1.0.0.tar.gz", repos=NULL, type="source")`. The analysis uses supplied pairs and does not call bedtools.

Download the three linked BMMC5 B-cell notebooks from the exact commit in raw form to a single folder under their original filenames. [The Python verifier](scent/verify.py) checks all three notebook hashes, extracts only their model definitions and runs [the reference comparison](scent/reference.R) with the same SCENT release. It compares coefficients, Wald statistics, basic probabilities, signed scores, adjusted values and native rescoring on synthetic data across two cell types. It tests a 5% boundary, a constant predictor, missing dependencies and invalid options. The checks require Python 3.11 or newer and R with SCENT available.

```sh
python -B docs/literature/scent/verify.py --java /path/to/java --jar /path/to/omicsmatic-0.4.1.jar --rscript /path/to/Rscript --notebooks raw-notebooks --work new-validation --receipt comparison.json
```
