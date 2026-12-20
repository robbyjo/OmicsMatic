# Which shared priors support a GWAS colocalization call?

**Only PP3 and PP4 available?** [Review reported colocalization probabilities](coloc-reported.md) without filling in missing hypotheses. R035 uses separate decisions for plasma proteins and primary tissues. Check allele order before interpreting effect directions.

**Check the prior before interpreting a call.** In [P201, Ibeh et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568790/), the methods give a shared-variant prior of 10⁻⁶. The [analysis code](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/GWAS_coloc/GWAS_coloc.R#L207-219) calls `coloc.abf` without a prior override. The [coloc 5.2.3 default](https://github.com/cran/coloc/blob/5.2.3/R/claudia.R#L303-L335) is 10⁻⁵. The sensitivity helper uses the fitted object's priors. All 565 published ranges with endpoints matched the script-based calculation.

## Check your own comparisons

The Java command finds the first and last passing grid points and reports **every contiguous run**. H3 represents association with distinct causal variants and H4 represents association with a shared causal variant. The example requires both high H4 and support for H4 relative to H3. The thresholds are strict. Choose a new output directory.

```text
java -jar omicsmatic.jar coloc-signals intervals --summary summary.tsv --rule "H4 > 0.8 & H4/H3 > 5" --points 100 --out ranges --no-config --no-log
```

Use a tab-separated header and one row per comparison. The following artificial example is exactly on a strict threshold. Its initial decision is FAIL even though some larger shared priors pass.

```tsv
comparison	nsnps	h0	h1	h2	h3	h4	p1	p2	p12
example	100	0.01	0.02	0.03	0.14	0.8	0.0001	0.0001	0.00001
```

Supply the effective SNP priors for each fitted comparison. The other [summary formats and rule syntax](coloc-prior-diagnostics.md) also work, including native ABF output. For raw R or signal tables provide `--p1`, `--p2` and `--p12`. Use full precision and at least two shared variants. Keep the prior order used in the fit. This implementation requires p1 ≤ p2, as the source helper uses p1 as the upper endpoint and rejects values above either prior. The default is 100 log-spaced points. The supported range is 2–10,000 points with a maximum of ten million per batch.

## Audit the released study

From the [public supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/mmc2.zip) extract `Supplementary_Tables_and_Files/Supplementary_Files/FileS1_COLOC.zip` unchanged. The Java command accepts the original inner ZIP or a single quoted R `*_coloc_res_sensitivity.tsv` file, optionally gzipped. Use the original R gene row names without adding an extra header. The analysis requires no R installation.

```text
java -jar omicsmatic.jar coloc-signals intervals --format p201 --summary FileS1_COLOC.zip --out study --no-config --no-log
```

The study compared splicing QTLs with 13 blood traits. The fixed rule is `H4 > 0.8 & H4/H3 > 5`. The authors intersected the variants before calling coloc. Use each row's shared count n for the original prior adjustment. When n times a prior is at least one, the corresponding effective prior becomes 1/(n+1). Starting marginal priors are both 10⁻⁴. The decision from the five published posteriors is independent of whether the grid contains any passing values.

| Question | Result on File S1 |
| --- | --- |
| How many original calls matched? | All 25,662 available decisions, including 68 passes in 45 genes and 12 traits. Seven genes passed for three traits each. |
| How many grid comparisons matched the published bounds? | All 25,437 evaluated grids. There were 565 with endpoints and 24,872 with no passing points. Three of the 565 require a source-only warning. |
| What if the released posteriors had been fitted with the stated 10⁻⁶ prior? | Holding those posteriors fixed and using 10⁻⁶ as the assumed starting prior for sensitivity produced 2,113 ranges with endpoints. All 2,113 differed from the released bounds. |
| What if we actually lower the shared prior to 10⁻⁶ for the same evidence? | Reweighting the ABF factors from the script default left two passing comparisons. Both concern ENSG00000186889, for mean corpuscular volume and mean corpuscular hemoglobin concentration. |

The last row is a conditional calculation on released posteriors. It assumes the script's scalar priors and changes the H4 weight by the new-to-old prior ratio before renormalizing. The other four weights stay fixed. It cannot establish the original settings of an unpublished run. No participant-level data, GWAS models or sQTL fits were rerun.

## Interpret the output

Read **`WARNINGS.md`** first. Check the following fields in `decisions.tsv` before using the results.

| Status or field | Interpretation and action |
| --- | --- |
| `NO_SHARED` (39) | There are no common variants. Check variant identifiers and overlap. Leave the baseline and grid missing. |
| `SINGLE_VARIANT` (26) | H3 has zero prior mass and the source adjustment yields undefined probabilities. Keep the initial decision separate. Seek a region with more overlap. |
| `GRID_REJECTED` (199) | Rounding an endpoint in the log-to-linear conversion takes it outside the source bounds. Verify the numerical environment and effective priors. Treat the interval as unavailable. |
| `SOURCE_ONLY` (897) | At least one hypothesis prior or posterior is invalid. Withhold that range from inference. Review locus size and priors. |
| `DIFFER` | Compare the recorded call or bounds with the calculated value. Check the original table, rule and fitted priors. |
| `SKIP3` or `FAIL2` | For exit 3 restore missing inputs or skip the unavailable analysis. For exit 2 correct the indicated input, rule or environment and use a new output path. |

* `call` is the initial decision. `n_pass` counts passing points. Missing means unavailable. Zero means the grid was evaluated with no passes.
* `lower` and `upper` are the extreme passing points on the sampled grid. These are neither continuous cutoffs nor confidence limits. Check `intervals.tsv` for gaps. Indices are one-based and inclusive.
* `reported_*` comes directly from File S1. `call_check` and `bounds_check` compare against it with exact decisions and 10⁻¹² relative tolerance on bounds. `other_*` treats 10⁻⁶ as the starting prior while holding the published posterior fixed. `paper_*` changes the ABF evidence weights as described above.
* `summary.tsv` counts decisions and distinct passing identifiers by trait and overall. Counts include flagged results for source comparison. The 68 initial passes here all had valid grids. `manifest.yaml` records the input hash and settings.

This command follows the original rounded-endpoint check. The separate [sensitivity command](coloc-prior-diagnostics.md) pins the two endpoints to their mathematical limits. Record any such change of method separately.

## Reproduce the checks

The [input manifest](../../tools/literature/coloc_intervals/inputs.json) gives digests, the archive path and the authors' script URL. Put the original `mmc2.zip` or `FileS1_COLOC.zip` and the pinned script saved as `analysis.R` in one folder. The [verifier](../../tools/literature/coloc_intervals/compare.py) requires Python 3.10+, Java 21, R with coloc 5.2.3 and data.table. Comparisons were tested with R 4.6.1 on Windows. Point `R_LIBS_USER` to the installed packages. Supply absolute paths to the executables and JAR. Skip reference verification if installation is unavailable.

```text
python -B tools/literature/coloc_intervals/compare.py --inputs reference --java JAVA --jar JAR --rscript RSCRIPT --report new-report.json
```

The verifier checks hashes before loading the three [source functions](../../tools/literature/coloc_intervals/reference.R). It compares both interval calculations, the original rule, run counts, negative grid priors and the separate ABF reweighting on each available row. It does not execute the authors' data-loading or association loop. See the [33-use review](coloc-prior-papers.tsv) for the other coloc applications.
