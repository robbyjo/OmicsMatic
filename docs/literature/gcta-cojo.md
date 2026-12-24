# GCTA conditional and joint analysis in Java

Use `gcta-tools cojo` to estimate the effect of a variant after accounting for other signals, fit a specified set jointly, select signals stepwise, or run reciprocal tests across phenotypes. The Java implementation accepts GWAS summaries and an external LD panel. It needs no installation of GCTA.

**Check ancestry, assembly, marker IDs, effect alleles and sample selection before fitting.** The reference must represent the LD structure of the GWAS. The method estimates approximate associations. A selected variant need not be causal. Use a new output directory for each run.

## Choose the analysis

From the project root after `executableJar`, replace the example paths with your files. The output directory is created by the command.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar gcta-tools cojo --mode select --bfile reference --cojo-file trait.ma --chr 1 --p 5e-8 --window-kb 10000 --collinear 0.9 --out selected
java -jar build/cli/omicsmatic-0.4.1.jar gcta-tools cojo --mode joint --bfile reference --cojo-file trait.ma --extract signals.txt --out fitted
java -jar build/cli/omicsmatic-0.4.1.jar gcta-tools cojo --mode condition --bfile reference --cojo-file trait.ma --condition adjust.txt --out adjusted
java -jar build/cli/omicsmatic-0.4.1.jar gcta-tools cojo --mode reciprocal --bfile reference --cojo-file trait.ma --other-file second.ma --pairs pairs.tsv --p 1.3e-8 --out paired
```

| Mode | Question | Read |
| --- | --- | --- |
| `select` | Which signals remain after joint testing? | `selection.tsv` traces entry, LD rejection and backward removal. `joint.tsv` gives retained estimates, `ld.tsv` signed correlations and `conditional.tsv` the remaining tests. |
| `joint` | What are the simultaneous effects in a prespecified model? | `joint.tsv` and `ld.tsv`. Without `--extract` all retained variants enter the fit. Confirm retained IDs against the intended list. |
| `condition` | What remains after adjusting for a specified set? | `given.tsv` and `conditional.tsv`. Every conditioning ID must pass QC. |
| `reciprocal` | Does either index pass after conditioning on the other? | `reciprocal.tsv` contains both effect alleles, both adjusted estimates, both SEs, both P values and the either-direction decision. |

### Supply the panel and summary

* `--bfile reference` resolves `reference.bed`, `reference.bim` and `reference.fam`. Use variant-major PLINK hard calls, numeric autosomes 1–22, positive physical positions, unique IDs and consistent sample order. Prepare the intended unrelated reference samples before running. The optional `--chr` filters the panel.
* `--cojo-file` takes a plain UTF-8 whitespace-delimited file with this exact header. The example shows one original row from the SMTpred tutorial. Use the entire input for the tutorial analysis.

```text
SNP A1 A2 freq b se p N
rs277672 T G 0.4959 0.0432032 0.0105 0.00003931 150064
```

A1 is the effect allele. Supply its frequency, the signed effect or log odds ratio, positive standard error, marginal P and sample size of at least 10 in compatible units. Both alleles must match directly or in reverse. The program counts A1 copies and mean-imputes missing calls within each marker. It does not infer complements, change builds or repair identifiers. The default `--diff-freq 0.2` excludes absolute frequency differences **at or above** 0.2. See `excluded.tsv` and the manifest for QC counts, including absent markers and intentional filters.

* `--extract` and `--condition` take one SNP ID per line without a header. Supply the original summary when narrowing the reference, since the full set of usable summary rows determines the median variance. Removing unmatched rows from the summary can change results.
* `--pairs` requires a tab-separated file with header `first` and `second`, followed by ordered ID pairs. The first statistic tests the first SNP given the second in `--cojo-file`. The reverse statistic uses `--other-file` when supplied and the first file otherwise. Both IDs must be usable in both summaries. Both analyses use the same reference. Select eligible pairs before running.

```tsv
first	second
rs277672	rs12132135
```

In reciprocal mode `either_passes` is YES if either conditional P is at most the threshold, NO if both are available and above it, and NA otherwise. The default 1.3 × 10⁻⁸ follows the [R035 osteoarthritis study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12119359/). Its candidate grouping, internal replication and index selection are separate study criteria. This command does not apply them.

## Statistical conventions

The method uses [Yang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3593158/) and the external-LD calculations in [GCTA 1.94.1](https://github.com/JianYang-Lab/GCTA/blob/6da64e9d8be838d01c34efb974e69c72e861f4c2/main/joint_meta.cpp). The [original software manual](https://yanglab.westlake.edu.cn/software/gcta/static/gcta_doc_latest.pdf#page=68) describes GCTA's options. The existing `gcta-tools --request` adapter remains available for explicitly configured original workflows.

For summary frequency f let h = 2f(1−f). Estimate V as the median of h N se² + h b² N/(N−1) over complete summary rows. Column `n` reports estimated effective sample size (V−h b²)/(h se²)+1. Column `p` is the two-sided normal P recomputed from b/se. The input P is checked and does not determine entry.

The diagonal D of the weighted covariance matrix B has entries hᵢ nᵢ. Off-diagonals are rᵢⱼ √(hᵢ hⱼ) min(nᵢ,nⱼ). The LD correlation r uses centered allele counts. Cross-products are zero on different chromosomes or at a separation **greater than or equal to** `--window-kb` (default 10,000 kb). The joint coefficient vector solves B bJ = D b with SEs from the diagonal of V B⁻¹. `LD_r` is signed LD with the next joint row, or zero for the last row.

For a candidate j, `bC` subtracts the weighted cross-products with fitted predictors times their joint effects divided by Dⱼⱼ from the marginal effect. Its standard error is √(V/Dⱼⱼ). Conditional and joint effects answer different questions. Multiple R² against selected genotypes must be below `--collinear` (default 0.9) for an available conditional test.

Selection starts with the largest absolute marginal z. Subsequent entries use the smallest conditional P strictly below `--p` (default 5 × 10⁻⁸). Ties use panel order. Backward elimination removes the largest joint P above the threshold. Above 0.001, elimination follows the forward phase. Java recomputes the remaining conditional estimates from the final retained model. Rejected and removed candidates stay out of the remaining set. No significant lead yields an explicit warning and header-only tables.

This implementation covers external hard-call LD. It excludes individual-level residual-variance estimation, genomic control, MTCOJO, sex chromosomes and fixed-count selection. Java factors reference and weighted covariance matrices in panel order. The source uses sparse factorization. Different pivot order or floating-point rounding may affect near-singular models or exact threshold ties. Large selected sets need memory proportional to the square of the fitted size. If memory is insufficient, increase the Java heap or use a justified chromosome or region and document the change.

## Check warnings before using results

**Read stderr, `analysis-status.json` and `WARNINGS.md`.** A missing file skips the analysis with `SKIP3` (exit 3). Restore the specified prerequisite. Invalid data, singular joint models and incomplete conditioning sets produce `FAIL2` (exit 2). Review the named variant, input order, filters and LD panel and retry in a new directory. Failed runs publish no result tables. Check `unavailable.tsv` for NA rows in conditional output. Missing or collinear tests provide no evidence for independence.

## What was checked

[Reproducible results](gcta-cojo/RESULTS.json) record input hashes, numerical comparisons and study limitations. The [verification script](../../tools/literature/gcta_cojo/verify.py) uses the original Windows or Linux GCTA 1.94.1 executable, Python 3.11 or later and openpyxl. The recorded Windows comparison covered 3,504 rows including 31,465 numeric fields and six NA fields. It checked the exact marker order and tolerated the six significant figures in original text exports. When installation is prohibited or prerequisites are missing, skip the optional comparison and record the missing prerequisite. The Java command remains available.

Use the public files named in the script's `FILES` mapping. Save the archive as `gcta.zip`, the [SMTpred teaching summary](https://github.com/uqrmaie1/smtpred/tree/563ba907aaf2bf13f817bf290a4c6ac86d62fa4f) as `traitC.txt`, and the workbooks by paper ID. The [GCTA Windows archive](https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.94.1-Win-x86_64.zip) supplies the same PLINK example. On Windows place an identical copy of its `libomp140.x86_64.dll` beside the executable as `libomp.dll` for this build. Keep all third-party software outside the repository.

```sh
python -B tools/literature/gcta_cojo/verify.py --inputs originals --gcta /path/to/gcta64 --jar build/cli/omicsmatic-0.4.1.jar --out comparison
```

* The complete SMTpred input supplied 299,729 records. After ID, allele and frequency checks, 159 were usable. With the illustrative 0.0001 threshold, Java and original GCTA selected rs277672 and rs12132135. A separate example derived marginal effects from 3,925 teaching samples and 1,000 markers. The teaching thresholds have no study interpretation.
* **Two original Windows stepwise runs at P = 0.01 failed during conditional export.** Their partial files were excluded. The verifier compares separate successful original joint and conditioning runs on the Java-selected sets. This tests the fitted models only at that threshold. The original Windows frequency command also terminated early. The verifier computes frequencies from observed calls. A separate constructed case tests backward removal and unavailable conditional results directly against original stepwise output.
* The reported joint estimates and SEs in [P126 Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549050/), [R003 Table 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387196/) and [P150 Table 12](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) give the same 5 × 10⁻⁸ decisions as the published joint P values in all 1,801 numeric rows. These are supplementary tables. Rounded effects yield small numerical differences. One zero in P150 is omitted from log-scale differences. R035 Table 3 contains 962 signal records and 339 index rows. These checks use reported outputs. The authors' reference panels and original GWAS inputs would be required to rerun selection.
