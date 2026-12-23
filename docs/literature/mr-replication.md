# Trace two-stage Mendelian randomization and colocalization

Use `study-stats mr-replication` to see which discovery associations survive replication and have supporting colocalization evidence. The native Java command takes either a specific AJHG supplement or your own aligned summary data. It uses Wald ratios, multiplicative random-effects inverse variance weighting (IVW) and Benjamini–Hochberg (BH) correction.

**Check the R053 discrepancy before using a gene list.** The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) reports 21 combinations and 16 genes. At PPH4 ≥ 0.8, Table S9 gives **23 fine-cell rows, 21 broad-cell combinations and 17 distinct genes**. Collapsing cell types accounts for the count of 21 but leaves 17 genes. Keep all rows until the authors' additional selection or reporting rule is known. Ten of the 38 fine-cell replication matches have opposite effect directions. Check allele orientation and cell definitions before interpreting them.

## Reproduce the public tables

Download [mmc2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256824.1/mmc2.xlsx) as `R053.xlsx`. The reader accepts only the original file with SHA-256 `0660d0d26ff2803b9795c9956c006da81c99f506b3d1adc429d4a9349d83beb7`. Use a source-built CLI and fresh output directories. These two commands first read the workbook and then rerun the same calculations from the exported TSV files.

```sh
java -jar omicsmatic.jar study-stats mr-replication --source r053 --input R053.xlsx --out published --no-config --no-log
java -jar omicsmatic.jar study-stats mr-replication --source tables --input published/instruments.tsv --map published/cells.tsv --signals published/signals.tsv --out replay --no-config --no-log
```

| Outcome | Discovery tests | Discovery hits | Broad replication tests | Broad hits | Replicated fine cells and genes | PPH4 ≥ 0.8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Coronary artery disease (CAD) | 11,671 | 134 | 15 | 14 | 17 | 12 |
| Large artery stroke (LAS) | 11,400 | 59 | 7 | 3 | 3 | 3 |
| Peripheral artery disease (PAD) | 11,276 | 247 | 19 | 17 | 18 | 8 |
| Total | 34,347 | 440 | 41 | 34 | 38 | 23 |

The 440 discovery hits correspond to 318 gene–outcome pairs and 414 broad-cell targets. Only 41 of those targets have estimable replication data. For LAS and LIPA, S9 labels the cell as Mono. MonoC is the sole eligible discovery child. The output preserves the original label and marks the match `UNIQUE_PARENT`.

**Review the allele assumptions.** The [authors' script](https://github.com/DeepVasc-Lab/3-step_sceQTLMR/blob/1d9694953d43eb94dc6efd2dc945851b3937ef15/analysispipeline_main.R#L68-L74) and [TwoSampleMR harmonization code](https://github.com/MRCIEU/TwoSampleMR/blob/v0.6.8/R/harmonise.R#L447-L458) motivate the discovery filter. Applying effect-only orientation to S1–S3 excludes palindromic SNPs. Missing exposure errors also exclude rows. Together these remove 8,645 of 56,375 discovery rows. S7 uses the supplied alignment for all 45 replication rows including four palindromes. These choices reproduce all 34,388 S4–S6 and S8 estimates. The supplement alone cannot establish the exact original preprocessing or package version.

## Use your own summary statistics

Supply UTF-8 tables with unique headers and tab-separated fields. Use stable identifiers without surrounding spaces. Complete allele harmonization, independence checks and LD clumping first. Supply every gene in each testing family so BH uses the intended denominator.

| Input | Required fields and meaning |
| --- | --- |
| `--map` | `fine` and `broad` give one broad replication cell per distinct fine discovery cell. Several fine cells may share one broad cell. |
| `--input` | `stage` is `discovery` or `replication`. Supply `outcome`, `cell`, `gene` and `snp`. Use the stage's cell resolution. Reserve `ALL` for the pooled counts. Provide a SNP only once per stage, outcome, cell and gene. |
| Alleles in `--input` | `exposure_ea`, `exposure_oa`, `outcome_ea` and `outcome_oa` are aligned effect and other alleles. Both pairs must match exactly, using distinct uppercase A, C, G or T. No automatic flips. |
| Effects in `--input` | `bx`, `sx`, `by`, `sy` are exposure and outcome effects and standard errors on their respective linear or log-effect scales. Use nonzero exposure effects, positive errors and raw exposure P values in `px`. Use `-` only for missing `sx`. |
| Orientation in `--input` | `orientation` is `effect_only` to exclude A/T and C/G pairs in either order, or `aligned` to trust the supplied alignment. Confirm ambiguous pairs independently. |
| Optional `--signals` | Supply `outcome`, `cell` (fine), `gene`, `source_cell`, unique within-group `signal` and `pph4` in [0, 1]. Each key must be a significant replication match. Use one source label per key, either the fine cell or its unambiguous parent. |

For each test, keep instruments with px < 0.00001, available sx and eligible orientation. A single instrument uses by/bx and sy/abs(bx). With multiple instruments, fit a zero-intercept regression weighted by 1/sy². Multiply the fixed-effect variance by max(1, Q/(n−1)). Use two-sided normal P values. Apply BH separately by stage, outcome and cell across estimable genes. Require q < 0.05 in each stage. Only include replication tests for broad targets with discovery hits.

## Interpret outputs and act on warnings

- Start with `analysis-status.json` and `WARNINGS.md`. Exit 3 (SKIP3) means a required file or map was unavailable. Restore it and retry. Exit 2 (FAIL2) means a validation or execution error. Correct the indicated problem and use a fresh output directory. Failed runs publish no result tables.
- On exit 0 inspect `instruments.tsv` for exclusion reasons and `unestimated.tsv` for groups without eligible instruments. A `NO_RESULT` warning means no group could be estimated. The replay recomputes each disposition.
- Compare the estimates, family sizes and q values in `estimates.tsv`. Workbook mode includes reported values. Investigate any `DIFFERENCE` before using a shortlist. Table mode reports `NO_REFERENCE`.
- Inspect `associations.tsv` alongside `cells.tsv` and `signals.tsv`. Distinguish absent replication data (`UNAVAILABLE`) from a tested result above the cutoff (`FDR_FAIL`). Review `OPPOSITE` directions. When several signals are supplied, the largest PPH4 wins, with first input order breaking ties. Missing posterior evidence stays `MISSING`.
- Use `summary.tsv` for distinct counts. The final row counts unique passing genes across outcomes. The command uses supplied posteriors. For separate model fitting see `coloc-signals --help`. This audit cannot establish a causal effect.

## Verify the comparison

The [machine-readable checks](mr-replication/RESULTS.json) record the publication, source checksums, catalog rows and error bounds. With Python 3.10+, Java, Rscript and internet access, run the [verifier](../../tools/literature/mr_replication/verify.py) in a fresh folder from the repository root.

```sh
python tools/literature/mr_replication/verify.py --workbook R053.xlsx --jar omicsmatic.jar --out comparison
```

It verifies the article, authors' code and [TwoSampleMR v0.6.8 source](https://github.com/MRCIEU/TwoSampleMR/blob/v0.6.8/R/mr.R) by checksum before using the original Wald and IVW functions in R. It independently reads all nine worksheets and uses R's BH adjustment. The tolerance for each fitted effect, standard error, P and q is 1e−10 × max(abs(reference), 1e−12). Each significance decision must agree. It checks replay, posterior matches, omitted groups and failed inputs. A comparison requires the pinned sources and Rscript. Normal Java analysis runs offline.
