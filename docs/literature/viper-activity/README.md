# Regulatory protein activity from expression

Use `viper-activity ttest` to form a two-group expression signature, `area` to score a signed target set, `viper` to infer activities with one regulatory network, or `meta` to combine scores from multiple networks. P134 used these operations to compare pancreatic cancer cell states. ARACNe supplied regulatory networks for that analysis. [Study methods](PAPERS.md) · [Published study](https://doi.org/10.1038/s41588-026-02714-8)

| Input TSV | Fields |
| --- | --- |
| Expression or a precomputed signature | `gene`, then one numeric column per sample or signature |
| Group labels for the t-test | `sample`, `group`, with one row per expression sample |
| Regulatory interactions | `network`, `regulator`, `target`, `tfmode`, `likelihood` |

Use the same gene identifiers in the expression and network tables. The mode of regulation (`tfmode`) ranges from −1 for repression to +1 for activation. The nonnegative likelihood weights the confidence in each interaction. A positive t statistic denotes higher mean expression in group 1. The single- and multi-network examples below take a previously prepared expression signature.

```sh
omicsmatic viper-activity ttest --expression normalized.tsv --groups groups.tsv \
    --group1 GLS --group2 MOS --out ttest-result

python3 tools/literature/viper-activity/signature_matrix.py ttest-result/signature.tsv signatures.tsv \
    --name GLS_minus_MOS

omicsmatic viper-activity area --expression signatures.tsv \
    --regulon signed-targets.tsv --minsize 20 --out enrichment-result

omicsmatic viper-activity viper --expression signatures.tsv --regulon one-network.tsv \
    --method none --minsize 25 --out activity-result

omicsmatic viper-activity meta --expression signatures.tsv --regulon networks.tsv \
    --method none --mvws 1 --minsize 25 --out multi-network-result
```

The projection selects the signed test statistic and reports how many nonfinite genes it omits. The full test results retain every input gene. Use a fresh output directory each time. Read `signature.tsv` for gene-level t statistics and probabilities, `activity.tsv` for normalized enrichment scores and `enrichment.tsv` for the aREA raw enrichment scores. **Inspect the run warnings before interpreting results.** Check sample-group assignments, target overlap, minimum regulon size and missing values. Zero within-group variance can yield undefined t statistics and p-values. Coverage can differ between networks. [Native implementation and supported options](NATIVE.md)

The original commands have an `-original` suffix and use an installed R package. Specify the release explicitly. Historical Bioconductor viper 1.6.1 declares GPL (≥2). More recent versions carry Columbia’s nonprofit internal-use terms. If the requested original package is unavailable, the command reports the missing dependency and the steps to configure it. [Original versions and setup](ORIGINAL.md) · [Historical license](https://github.com/bioc/viper/blob/c7b6b9ce68691f934fcfcef1a33fba4253263cc8/DESCRIPTION) · [Columbia terms](https://califano.c2b2.columbia.edu/viper-license)

P134’s nine untreated profiles allow a direct numerical check of the GLS–MOS expression contrast. The study’s exact normalization parameters were unavailable. The comparison records the effect of two normalization choices and of analyzing each GLS cell line separately. [Samples, validation and biological limits](CONTRAST.md)
