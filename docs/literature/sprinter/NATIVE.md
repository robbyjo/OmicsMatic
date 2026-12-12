# SPRINTER clone proliferation

P079 examines how often cells in each tumour clone occupy S or G2 phase. The Java command calculates the observed fractions from an existing table of per-cell clone and phase annotations. To start from binned sequencing read counts, the separate `sprinter run-original` command requires an eligible upstream installation. [Paper](https://doi.org/10.1038/s41588-024-01989-z) · [Authors’ processed data](https://zenodo.org/records/13754279) · [Original adapter](ORIGINAL.md)

```shell
java -jar omicsmatic-0.4.1.jar sprinter clone-proliferation --input annotations.tsv.gz --out clone-summary
```

Supply one row per cell. The command recognizes `CELL`, sample identifiers in `SAMPLE` or `TUMOUR`, clone assignments in `SPRINTER_CLONE`, `PREDICTED_CLONE` or `MERGED_CLONE`, and phases in `SPRINTER_PHASE` or `PREDICTED_PHASE`. With custom headers, supply `--sample-column`, `--cell-column`, `--clone-column` or `--phase-column`. If a file pools samples and uses different sample headers, name the grouping column explicitly. An input without a sample column represents a single sample.

Read `clone-proliferation.tsv` for G1, S and G2 counts by sample and clone. All three fractions use the number of assigned cells with a resolved phase as their denominator. The fraction in S or G2 is `(N_S + N_G2) / N_CELLS`. The G2:S ratio uses only S cells as its denominator and reports `Infinity` for positive G2 with zero S and `NaN` when both are zero. These are observed fractions. The paper also reports bootstrap estimates under additional selection criteria.

**Warnings and recovery.** Read `WARNINGS.md` and `manifest.yaml` for excluded cell counts. A blank clone excludes the cell before phase assessment. An unresolved `G1_G2` phase on an assigned cell also excludes it. Exit 3 means the input file is missing or every cell was excluded. Supply the per-cell table, check the selected columns and rerun in a fresh output directory. For exit 2, correct the reported input problem, such as a repeated cell ID within a sample or an unrecognized phase.

## How well did the published calls identify sorted cells?

Sorting provides an independent label for whether a cell was in S phase. We compared the four deposited methods on the same cells in each resampling population. For SPRINTER, the fraction correctly classified depended on the position within S phase.

| Sorted phase | Diploid HCT116 | Tetraploid HCT116 |
| --- | ---: | ---: |
| G1 | 97.2% | 99.8% |
| Early S | 37.4% | 12.3% |
| Mid S | 98.8% | 100% |
| Late S | 98.5% | 98.5% |
| G2 | 98.4% | 99.6% |

Each value averages 100 resampling populations. G1 and G2 use a correct non-S call as the endpoint. There were 3,077 distinct diploid cells and 3,087 distinct tetraploid cells across these tables. Cells recur in different populations. The Figure 2a caption specifies 500 cells per population, while the deposit contains 1,500 per population and method. The table above uses all deposited rows. The subset used for plotting remains unresolved. [Published Figure 2](https://doi.org/10.1038/s41588-024-01989-z) · [Counts and accuracy for all four methods](P079-SORTED-CELLS.json)
