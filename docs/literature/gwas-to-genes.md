# GWAS to Genes

The [R009 population study](https://doi.org/10.1038/s41588-025-02364-2) used the [Kentistou et al. G2G framework](https://doi.org/10.1038/s41588-024-01798-4) to prioritize genes near independent GWAS signals. These Java operations handle per-pair scoring and discovery-specific gene assignment. Inputs must already have undergone signal selection, conditional testing, LD checks and functional annotation. Use one trait per run. A winning gene is a statistical candidate. A score does not establish causation.

## Run

```sh
java -jar omicsmatic.jar gwas-to-genes score --evidence evidence.tsv --out scored
java -jar omicsmatic.jar gwas-to-genes assign --genes scored/genes.tsv --signals discovery.tsv --out assigned
```

Substitute the actual JAR filename. Use fresh directories and tab-separated, case-sensitive headers. You can run assign directly with precomputed gene scores.

### Score

Each row describes one gene–signal pair in one stratum. Use GRCh37 coordinates with one consistent coordinate convention, and one record per gene within the gene map. Keep the original identifiers.

| Field | Meaning |
| --- | --- |
| stratum, gene, signal, chr | Discovery analysis, gene, variant and chromosome. Signal names cannot contain commas. |
| start, end, pos, ld_bp | Positive gene boundaries in ascending order, signal position, nonnegative LD window length for pairwise r² above 0.50. |
| closest, pops | Use 1 for closest or PoPS-prioritized, respectively, and 0 otherwise. Each contributes 1.5. Mark intragenic assignments in the prepared evidence. |
| eqtl, pqtl | Each accepts none, smr, coloc or both, worth 0, 1, 1 or 1.5. Use reviewed SMR-HEIDI and colocalization calls. |
| eqtl_independent, pqtl_independent | Use 1 to add a point when the supported shared variant has r² below 0.05 with the proximal signal. Otherwise use 0. |
| magma_fdr, coding | A coding-only MAGMA adjusted P below 0.05 adds 0.5. For a linked coding variant, use benign for tolerated or benign predictions (+0.5), damaging for damaging or deleterious predictions (+1), or none (+0). The two components together count as one source. |
| abc | Use 1 for supporting activity-by-contact evidence (+1), otherwise 0. |

Supply actual adjusted P values and reviewed calls. Missing measurements must be resolved upstream. The command retains positive scores when the signal lies within 500,000 bases of either gene endpoint, inclusive. Long genes can span a signal with neither endpoint in range. The window follows the endpoint rule in R009. Its separate 50 kb results table does not specify these assignments.

Within each stratum, an ordinary linear regression with intercept removes the LD window effect from pair scores. The best residual per gene receives a single extra point when multiple signals contribute. The best pair supplies the source count. A second regression removes the gene length effect (end minus start). Constant predictors use an intercept alone and generate warnings. The implementation adds the two coding components, breaks equal pair residuals by signal identifier and orders equal gene scores by name. Its percentile is 100 minus the floor of 100 times the zero-based rank divided by the stratum size. The paper leaves some implementation details open. Use the supplied publication percentiles when checking its published assignments. Review pairs.tsv, excluded.tsv and genes.tsv.

### Assign

Use one row per gene and stratum in the genes file, with stratum, gene, score, n_sources (1–6), percentile (1–100) and signals (comma-separated). Supply stratum and signal in the discovery file. Each request uses only the specified stratum. Repeated links within a gene row count once with a warning. Duplicate gene rows or discovery keys fail.

The command reports up to three distinct genes per signal in top.tsv, ordered by descending score. Only a winner supported by two or more sources contributes to genes-selected.tsv. Gene names appearing in multiple strata count once. The output includes the number of discovery strata. Missing matches appear in unassigned.tsv. Negative residuals are valid.

**SKIP3** means restore the specified file. **FAIL2** means correct malformed data or inconsistent coordinates and use a new output directory. Inspect WARNINGS.md and analysis-status.json before using results.

## Verification

Download the [original method workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11250262.1/41588_2024_1798_MOESM4_ESM.xlsx) as inputs/cr18.xlsx. The [verifier](gwas-to-genes/verify.py) uses Python 3.11 or later with NumPy and openpyxl.

```sh
python -B docs/literature/gwas-to-genes/verify.py --source inputs --work new-check --java /path/to/java --jar omicsmatic.jar --receipt comparison.json
```

The assignment test takes discovery signals from Table 2 and the published final scores from Tables 13 and 14. It checks all 9,444 source counts against the six evidence columns. The independent targets are Table 19 for per-signal results and Table 18 for distinct high-confidence genes. All 1,062 available top lists match, including centiles and source counts. The other 18 signals are unassigned. All 665 selected genes match, including 39 represented in both strata. Repeated links for LSP1 would otherwise displace a third candidate.

A separate synthetic calculation compares both regression stages against NumPy least squares and explicit source sums. These checks do not reconstruct the inputs to the original GWAS, prove equivalence of every scoring convention, or reproduce the R009 cohort analysis.
