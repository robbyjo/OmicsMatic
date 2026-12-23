# Regional lead selection and joint regression

Use `study-stats joint-leads` to follow the [R010 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513840/) from region-level summary statistics and signed LD through credible-set selection and a joint refit. The [authors' analysis script](https://github.com/comp-med/ukb-mgwas/blob/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/03_finemapping/05_run_susie.R) determines the numerical rules. Prepare **one locus and one phenotype per invocation**.

**Use the correct stage.** If you have the original published Supplementary Table 5, go to [Check the published refits](#check-the-published-refits). That table cannot reconstruct the initial joint model. For your own participants, verify eligibility, sample alignment, effect alleles, reference ancestry and genome build before running a model. Keep participant-level data private.

## Try the workflow

Replace `omicsmatic.jar` with the executable JAR. Substitute absolute paths for `RSCRIPT` and `RLIB`. The original scan requires susieR 0.12.35. The subsequent selection, regressions and workbook checks run in Java. Omit `--library RLIB` if the correct version is already available to Rscript. Use fresh output directories.

The [example generator](../../tools/literature/joint_leads/study.py) creates 600 artificial participants, 14 variants and a separate table of threshold cases. Run the commands below from the repository root.

```sh
python tools/literature/joint_leads/study.py example
java -jar omicsmatic.jar study-stats joint-leads --source scan --input example/variants.tsv --ld example/ld.tsv --rscript RSCRIPT --library RLIB --out scan
java -jar omicsmatic.jar study-stats joint-leads --source models --input example/variants.tsv --ld example/ld.tsv --samples example/samples.tsv --fits scan/fits.tsv --out refit
java -jar omicsmatic.jar study-stats joint-leads --source models --input example/variants.tsv --ld example/ld.tsv --samples example/samples.tsv --rscript RSCRIPT --library RLIB --out combined
java -jar omicsmatic.jar study-stats joint-leads --source filter --input example/filter.tsv --out filter
```

The first command after data generation identifies candidate leads. Read `scan/leads.tsv` before preparing dosages. The next command reuses the saved fits and performs both regressions. The combined command performs the same analysis in one pass. The final command checks selection rules alone using supplied initial statistics.

## Prepare inputs

Use tab-separated text and headers in the indicated order. Each variant ID and each marker label must be unique. Avoid spaces, quotation marks, @ and reserved labels NA and variant_id. A marker is the study's MarkerName used for sorting. Its sorted allele pair cannot tell you which allele was counted.

| Input | Columns and checks |
| --- | --- |
| Variants | `variant_id marker allele0 allele1 beta se log10p`. Name the dosage allele as allele1. Use the marginal beta for that allele, positive standard error and nonnegative −log₁₀(P). Preserve `Inf` for reported underflow. |
| LD | `variant_id` followed by all variant IDs. Rows and columns must follow the variant table exactly. Supply a symmetric signed correlation matrix aligned to the same alleles. Following the script, off-diagonal NA cells become zero and the diagonal becomes one. Review every replacement warning. |
| Participants | `sample phenotype age sex pc1` through `pc10`, then one `variant_id@allele1` dosage column per candidate. Additional aligned variants from the region are allowed. Use unique sample IDs, numeric covariates and dosages in [0, 2]. Mark missing fields as `NA`. Join and restrict the cohort before analysis. |
| Saved fits | `L state variant_id cs pip`. Supply all L values from 2 to 10 in ascending order. Within each run use the original variant order, an `OK` or `NONCONVERGED` state, a positive SuSiE set index or −1 and PIP in [0, 1]. For a failed run supply one row with `ERROR` and three NA fields. Use `summary(fit)$vars` aligned by variable index. Overlapping memberships follow the original summary function's last assignment. |
| Filter | `variant_id beta log10p joint_beta joint_p`. Supply one row per candidate from the first fit. The marginal column is −log₁₀(P). The joint column is a raw probability. |

The authors selected unrelated British European participants and excluded the MHC during region preparation. Their repository references a private dosage helper. Supply your own checked, allele-aligned merged table. The command does not infer eligibility or reconstruct dosages from LD.

## Read the decisions

1. The original scanner calls `susieR::susie_rss` for L = 2 through 10 in one R process with seed 42, z = beta/se, sample size 434,646, coverage 0.95, minimum absolute correlation 0.1 and at most 10,000 iterations. These settings describe R010. For a different population or study size, supply your own saved summaries and state how they were obtained. The scanner writes `fits.tsv`, `session.txt` and `runtime.log`.
2. In each run, the highest-PIP variant in each positive set is the lead. The first positional maximum wins a tie. Discard runs with no sets or **any** pair of leads at r² ≥ 0.25. Select the last eligible L. The paper describes a strict greater-than boundary and the largest number of sets. The [released code](https://github.com/comp-med/ukb-mgwas/blob/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/03_finemapping/05_run_susie.R#L103-L166) uses the inclusive cutoff and last surviving fit. Inspect `scans.tsv` for skipped errors, ties, nonconvergence and LD. As in the script, a nonconverged fit with sets can remain eligible.
3. Fit the candidate dosages jointly with an intercept, age, sex and ten PCs. The Java Gaussian model uses complete cases, estimated residual variance and two-sided t tests. It checks predictor order and redundancy at relative tolerance 10⁻¹¹, warns about omitted aliased covariates and rejects unestimable dosage effects. Review borderline designs against your original software.
4. In `selection.tsv`, require marginal −log₁₀(P) > 7.3, joint P < 5 × 10⁻⁸, matching effect directions and absolute joint beta strictly inside the interval from 75% to 125% of the absolute marginal beta. A zero marginal coefficient cannot pass the strict interval. The two significance thresholds differ slightly. Keep their original scales.
5. Refit once with retained leads and recompute complete cases. Compare the two sample counts and residual degrees of freedom in `summary.tsv`. The example goes from 478 to 598 complete cases after the third lead drops out. One retained lead falls outside the initial criteria after refitting. It remains in the model.
6. `variants.tsv` preserves all variants and original PIPs. Rejected sets become −1. Only retained regression leads get refit estimates. The final LD lead follows the first maximum PIP after sorting by marker. Check marker collation if ties occurred. Java uses string order. The original R session's collation may differ.

## Check the published refits

Use the [original Supplementary Tables workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12513840.1/41588_2025_2355_MOESM4_ESM.xlsx) as `R010.xlsx`. Preserve its bytes. This is a separate checksum-pinned audit of Supplementary Table 5 that needs no R installation.

```sh
java -jar omicsmatic.jar study-stats joint-leads --source r010 --input R010.xlsx --out published
```

The table contains 43,322 leads across 249 traits and 763 regions. Keep `source_row` in `published.tsv` as the record key. A phenotype and LD group can contain more than one lead. The audit preserves the 18 blank hg38 positions and all 831 reported joint `Inf` values. Both published P columns are on the negative base-10 log scale.

| Comparison on refitted SuSiE estimates | Rows |
| --- | ---: |
| Inside all initial thresholds | 41,429 |
| Outside joint significance alone | 311 |
| Outside magnitude alone | 613 |
| Outside both | 145 |
| Total SuSiE | 42,498 |

**Do not classify these 1,069 differences as original selection errors.** The [authors refitted after screening](https://github.com/comp-med/ukb-mgwas/blob/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/03_finemapping/05_run_susie.R#L243-L309). Initial coefficients and participant inputs are needed to check actual selection. The other 824 leads came from the Wakefield branch. They have no SuSiE decision flags.

## Warnings and required actions

* **WAKEFIELD_REQUIRED** in `summary.tsv` means the diagnostic finished without an eligible run or surviving lead. No fine-mapped variant table is produced. Skip the fallback until the original `function_wakefield.R` is available and qualified.
* **SKIP3** means an input, executable, library or required version was unavailable. Restore the named files. Install [susieR 0.12.35](https://cran.r-project.org/src/contrib/Archive/susieR/susieR_0.12.35.tar.gz) with its dependencies in an isolated library where permitted, use verified saved fits, or skip the analysis. The command never installs software. Only the scan requires R.
* **FAIL2** means no analytical result is accepted. Review labels, dosage orientation, matrix dimensions, collinearity, runtime diagnostics and the workbook checksum. All nine fits failing is an error. The R timeout defaults to 3,600 seconds and can be changed using `--timeout`. Retry with a new directory.
* **Read WARNINGS.md on success.** Missing LD replacement, nonconvergence, underflow, dropped covariates and changed participant counts need review before interpretation. Explicitly verify the relationship between LD and the study sample.

## Reproduce the checks

[Validation results](joint-leads/RESULTS.json) cover the complete published refit table plus an independent synthetic comparison using [R](../../tools/literature/joint_leads/reference.R). The checks use R 4.6.1 with susieR 0.12.35. The authors' workflow referenced R 4.3.2. Reproducing the original participant-level results still requires their inputs, dosage bindings and historical environment.

```sh
python tools/literature/joint_leads/verify.py --java JAVA --jar omicsmatic.jar --rscript RSCRIPT --library RLIB --workbook R010.xlsx --out verified
```

Use absolute executable and library paths. The verifier also compares the saved-fit and combined commands, a redundant PC, failed prerequisites, all 126 example variant-by-fit rows and the six threshold cases.
