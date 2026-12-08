# VEST4 missense variant scores

The KDM2A study reported one raw score per selected transcript. The popEVE study deposited VEST4 scores alongside variant observations and used those scores for ranking and severity comparisons. Run `omicsmatic vest4 --help` to see the five operations. [KDM2A study](https://doi.org/10.1016/j.ajhg.2025.12.004) · [popEVE study](https://doi.org/10.1038/s41588-025-02400-1) · [Paper review](PAPERS.md)

## Annotate a variant

```shell
omicsmatic vest4 annotate --input variants.tsv --build GRCh38 \
    --dbnsfp dbNSFP4.7a_variant.chr11.gz --out kdm2a
omicsmatic vest4 evidence --input kdm2a/transcripts.tsv --score VEST4_score \
    --id Ensembl_transcriptid --out kdm2a-evidence
```

Provide forward genomic alleles in a VCF or TSV columns `chrom`, `pos` (one-based), `ref` and `alt`. For a transcript-specific comparison include the exact source transcript in a TSV column named `transcript`. Optional selectors include `protein`, `aaref`, `aapos` and `aaalt`. Inspect one status per alternate in `annotations.tsv` and one row per matching source slot in `transcripts.tsv`. The latter preserves missing scores, transcript identities and the separate dbNSFP variant rank. GRCh37 secondary-coordinate lookup requires the matching indexed FASTA with `--reference`. [Native annotation](ANNOTATION.md)

The default aggregation is `none`. Use `--aggregate max` or `--aggregate mean` when the analysis calls for one value across the selected effects. In the KDM2A study the reported transcripts reproduced all 11 printed scores. Taking the maximum across transcripts reproduced zero. In popEVE, 127 genomic alleles had multiple distinct deposited scores. Collapsing the table by allele changes the observations used for benchmarking. [Study validation](PAPERS.md)

`omicsmatic vest4 original` runs the original OpenCRAVAT VEST4 module with its released mapper and data and reports the engine’s transcript choices. [Original runtime and recovery](ORIGINAL.md)

## Benchmark scores

```shell
omicsmatic vest4 benchmark --input scored.tsv --label is_case --score raw_score \
    --unit subject --max-positives 2982 --out ranked
omicsmatic vest4 severity-odds --input counts.tsv --out severity
```

Use binary labels 0 and 1. With `--unit`, each subject contributes its highest available score under the default `--direction higher`. Otherwise each row contributes one observation. `--group` produces results for each named group. `metrics.tsv` gives missing units, average precision and ROC AUC. `precision-recall.tsv` gives cumulative precision and recall at each distinct threshold. ROC AUC gives half credit to ties.

When a positive count cap is supplied, `capped_average_precision` clips the final recall increment and uses the precision of the full tie. `capped_precision_average_precision` also caps true positives in that boundary precision, retaining all tied false positives. The popEVE all-case boundary contained 37 cases and three controls. The second convention reproduces the published 0.923651345. Conventional average precision uses every scored positive. The diagnosed-case comparison depends on how the subset is selected from the supplement. [Published comparison](PAPERS.md)

For `severity-odds`, supply `phenotype`, `model`, `a`, `b`, `c` and `d` in the TSV. The odds ratio is ad/(bc). The output includes the log-Wald interval and signed between-model contrasts under the independent-variance convention used in the publication. Both the published two-sided expression and a numerically stable upper-tail calculation are reported. Zero cells produce warnings and blank undefined comparisons.

An independent arithmetic check used MyVariant build 20250624, dbNSFP 4.8a and the May 2025 ClinVar snapshot. Four gene queries returned 22,324 records. The analysis retained 3,010 alleles whose available condition records each assigned a consistent benign or pathogenic direction (including likely classifications). The benchmark used the maximum reported raw transcript score and compared each gene and the pooled panel with scikit-learn. All average precision and ROC AUC values agreed within 2.23 × 10⁻¹⁶. These descriptive results depend on that panel’s ascertainment and class mix. [Public dataset selection and generation-pinned restore](CLINVAR-REFERENCES.json) · [Numerical checks](CLINVAR-COMPARISON.json) · [Reproducible query and selection](../../../tools/literature/vest4/clinvar_reference.py)

## Interpret a raw score

`vest4 evidence` applies the 2022 missense calibration to one raw VEST4 score per row. Scores at or below 0.302 give BP4 moderate. Above 0.302 through 0.449 gives BP4 supporting. Scores at or above 0.764, 0.861 and 0.965 enter PP3 supporting, moderate and strong respectively. The intervening interval is indeterminate. Missing scores remain missing. Computational evidence is one component of variant assessment. [Pejaver et al., Table 2](https://doi.org/10.1016/j.ajhg.2022.10.013)

**Warnings and recovery.** Exit 3 identifies a missing prerequisite. Exit 2 identifies invalid inputs or a failed analysis. Read `WARNINGS.md`, `analysis-status.json` and per-allele statuses, correct the indicated issue, and rerun in a new directory. A successful command can emit warnings for individual missing scores. [Packaged validation](BUILD.json)
