# GLEANR sample-sharing adjustment from fitted LDSC intercepts

`ldsc-tools gleanr-covariance` builds the residual-correlation matrix and the right-whitening transform described by [Omdahl et al., AJHG, Equation 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461026/). It starts from cross-trait intercept estimates. A genetic correlation measures a different quantity. The command runs in Java without an R installation.

**P244 reproduction remains pending.** The [public deposit](https://zenodo.org/records/15190916) provides the final factor fit. We could verify the 137-trait order, but could not find the original pairwise estimates, standard errors, SD report or a saved 137-by-137 overlap matrix. Obtain these and the exact testing family before claiming a study reconstruction. The operation ends at covariance adjustment and whitening. It does not fit latent factors.

## Input and commands

All tables use a tab-separated header, with optional gzip compression. Supply 2 to 512 traits. Use one exact identifier per trait throughout, reserving the literal column name `trait`. Keep study and reference populations, allele orientation, and sample definitions consistent.

1. Prepare [the full LDSC batch](ldsc-batch.md). For example, the command below uses a small **test fixture** with M of 1,000 and four jackknife blocks. Supply your actual reference M, LD weights, SNP population, model and block settings for research.
2. Make `selected.tsv` with columns `trait` and `sample_sd` in the desired matrix order. Use the **sample standard deviation of munged Z scores before clumping** for each selected trait, omitting missing values, as in the [source QC script](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/src/qc_check_munged_ss.R). Require finite, positive values. Keep the same name mapping in every input. No automatic R name conversion occurs.
3. Use the complete fitted `batch/diagnostics.tsv`. Require `trait1`, `trait2`, `status` equal to `OK`, `gcov_intercept` and `gcov_intercept_se`. The field in `pairs.tsv` records a model setting. Supply every distinct pair from the testing family, including those for traits later removed. Use `--screen` with the original roster (a `trait` column is required). The batch roster itself works.

```sh
java -jar omicsmatic.jar ldsc-tools rg-batch --traits studies.tsv --reference reference.tsv --m 1000 --n-blocks 4 --pairs all --model free --out batch
java -jar omicsmatic.jar ldsc-tools gleanr-covariance --traits selected.tsv --diagnostics batch/diagnostics.tsv --screen studies.tsv --out overlap
```

When upstream filtering is already complete, use the prepared mode with the selected pairs and corresponding unscaled SEs. A zero denotes an actual zero estimate or a documented filter decision. Do not turn missing estimates into zero.

```sh
java -jar omicsmatic.jar ldsc-tools gleanr-covariance --traits selected.tsv --diagnostics prepared.tsv --filter prepared --out adjusted
```

## Calculation and decisions

* The [screening code](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/src/postMungeUtils.R#L353-L384) uses two-sided normal tests. Apply Benjamini–Hochberg across all defined rows. Set intercepts with q > 0.05 to zero, then zero intervals that strictly contain zero at 1.96 standard errors. A zero divided by zero is omitted from adjustment and assigned q = 1. A nonzero estimate with zero SE has p = 0. Review all zero errors.
* Subset **after** filtering. The [selection workflow](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/PanUKBB_analysis/analysis/trait_selection_part2_postLDSC.Rmd#L227-L248) has 194 initial and 137 final traits. Those correspond to 18,721 and 9,316 unique unordered pairs. Omitting `--screen` limits the testing family to the selected traits. A smaller family can change admission.
* Supply one orientation by default. If the original screen included both directions, set `--reciprocal true` and include both fitted rows. Each contributes to BH. A single orientation is mirrored. Repeating an identical direction fails. Reordering a panel with different reciprocal estimates may affect downstream results.
* **Source sign warning.** In the [archived reader](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/gleanr_source_backup/R/read_in_tools.R#L147-L180), any absolute entry above one triggers a matrix-wide sign operation. Outliers become signed 0.98, and in-range negative entries turn positive. This behavior is preserved and reported. Check the pre-coercion values before interpretation. A separate check applies to the SE matrix.
* Scale off-diagonal estimates and their errors by the reciprocal product of the two sample SDs. Keep diagonal correlations at one. Apply [complete linkage](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/gleanr_source_backup/R/data_decorrelation.R) on 1 − |C| using the lower triangle. Cut at height 1 − `--block-threshold` (default threshold 0.2). Zero all between-group entries.
* Sum squared scaled errors only at nonzero within-group off-diagonal positions. Divide by the sum of the corresponding squared scaled estimates to get γ. Both directions count. Multiply off-diagonal values by 1 − γ. An identity matrix bypasses shrinkage and reports γ as NA.
* Use the adjusted upper triangle to form a symmetric matrix S. Require the smallest eigenvalue to be at least 10⁻⁸. With upper Cholesky factor U, the right whitener is W = U⁻¹. For a row matrix X with matching trait columns, use XW. Verify WᵀSW = I to maximum absolute error 10⁻⁷. No positive-definite repair is applied.

## Outputs and warnings

Review `analysis-status.json`, any `WARNINGS.md` and `summary.tsv` before using the matrices. `screening.tsv` preserves the tested rows, p, q, decisions and panel membership. `blocks.tsv` records panel order, SDs and group membership. `filtered.tsv`, `scaled.tsv`, `blocked.tsv` and `adjusted.tsv` retain successive matrices. `whitening-input.tsv` records the symmetric matrix used to compute `whitener.tsv`.

**Exit 3** means a required file is unavailable. Restore it or skip the analysis. **Exit 2** means the supplied data, model or arguments failed validation. Inspect stderr and any warning file. Resolve non-OK fits, missing pairs, conflicting IDs, impossible shrinkage or failed numerical checks before retrying in a fresh directory. Never fill missing studies with nominal estimates.

## Independent checks

[The verifier](../../tools/literature/gleanr_covariance/verify.py) requires Python 3.11+, base R with data.table, Matrix, matrixcalc and matrixStats, and the built JAR. The optional download retrieves pinned public inputs including the 652 MB [Zenodo archive](https://zenodo.org/records/15190916). Omit `--fetch` to use a restored directory. If local policy prevents dependency installation, skip the comparison and report the missing requirements.

```sh
python tools/literature/gleanr_covariance/verify.py --jar omicsmatic.jar --references references --fetch --out comparison.json
```

The verifier checks the published model order (six identifiers require R name conversion), the GLEANR example, a sign-change control and a **synthetic** 194-trait screen on the original rosters. The UKBB and FinnGen 42-trait comparisons assess block membership and SD round trips. Each retains 16 unordered pairs. The deposited scaled matrices have 101 and 87 asymmetric pairs respectively. Two FinnGen differences persist after shrinkage. These controls recover an implied γ from the reported ratios. They cannot independently validate the authors' γ without the original SEs.
