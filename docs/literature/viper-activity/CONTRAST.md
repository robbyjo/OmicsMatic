# Untreated pancreatic cell-line contrast in P134

P134 used the VIPER package’s two-sample t-test to construct an expression signature for the gastrointestinal lineage state (GLS) versus the morphogenic state (MOS) in unperturbed pancreatic cancer cell lines. The positive group comprises HPAFII and PATU8988S, and the reference group is KP4. GEO series GSE161368 contains three untreated profiles per line. Its metadata identifies HPAFII as GSM4905468–GSM4905470, KP4 as GSM4905519–GSM4905521 and PATU8988S as GSM4905534–GSM4905536. The separate six-cell-line series GSE159918 contains one profile per line. [Study](https://doi.org/10.1038/s41588-026-02714-8) · [Replicated experiment](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161368) · [Six-line series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159918)

**Use the nine untreated profiles for this comparison.** The count matrix uses unique Entrez gene IDs and contains 44,864 fractional estimated counts across these columns. The reference preparation preserves the original numeric strings and verifies the sample titles against the treatment metadata. It retains all 25,448 rows, including 7,844 genes with zero counts in all nine samples. These genes have undefined test statistics and probabilities. [Source files, checksums and GCS restoration records](CONTRAST-REFERENCES.json)

## What can be reproduced

The authors describe log-normalized expression. The accessible methods do not identify every normalization parameter or provide the tested gene-level statistic table. Our primary reconstruction uses log2(1 + counts per million). A sensitivity calculation uses log2(1 + counts divided by a median-ratio size factor), with the size factors estimated from genes positive in all nine samples. Both transformations retain fractional counts. The GPL-licensed historical R release 1.6.1 describes the two-group statistic using pooled within-group variance and degrees of freedom equal to the sum of the two group sizes minus two. The paper did not pin this R release. [Historical release metadata](https://github.com/bioc/viper/blob/c7b6b9ce68691f934fcfcef1a33fba4253263cc8/DESCRIPTION) · [Published two-group implementation](https://github.com/bioc/viper/blob/c7b6b9ce68691f934fcfcef1a33fba4253263cc8/R/general.r)

| Comparison | Genes finite in both | Spearman correlation of t statistics | Shared among top 50 positive | Shared among top 50 negative |
| --- | ---: | ---: | ---: | ---: |
| Pooled versus Welch, log-CPM | 17,604 | 0.9923 | 36 | 24 |
| Log-CPM versus median-ratio, pooled | 17,604 | 0.9851 | 46 | 43 |
| HPAFII versus KP4 compared with PATU8988S versus KP4, pooled | 16,534 | 0.6327 | 9 | 6 |

In the pooled GLS–MOS log-CPM contrast, 3,054 genes passed a 5% Benjamini–Hochberg cutoff using the pooled t-test. Welch’s test yielded 3,213, and the two decisions differed for 1,319 genes. Adjustment was performed across the finite probabilities. Across the two GLS lines tested separately against KP4, 4,258 of 16,534 jointly testable genes changed direction. The independent biological contexts are the three cell lines. Replicate-level p-values describe this experiment and the reported normalization. [Complete sensitivity calculations](CONTRAST-SENSITIVITY.json)

The reference script checks each variance formula on 101 genes per profile against the corresponding base R `t.test` call. Across the four profiles, Java and the packaged R adapter each reproduced the direct R test on all 101,792 gene-by-contrast records, including the 32,446 undefined statistics. The largest absolute Java differences were 3.53 × 10⁻¹² for the t statistic and 3.34 × 10⁻¹⁴ for the p-value. [Packaged numerical comparison](CONTRAST-COMPARISON.json)

## Reproduce

Restore the two exact generations, then prepare the nine-sample matrices and the two six-sample contrasts. Run on a host with Google Cloud access, R with jsonlite, Python 3 and a built project JAR. Use fresh output paths.

```sh
tools=tools/literature/viper-activity
docs=docs/literature/viper-activity
python3 -B "$tools/contrast_references.py" restore refs "$docs/CONTRAST-REFERENCES.json"
Rscript --vanilla "$tools/contrast_prepare.R" refs normalized
Rscript --vanilla "$tools/contrast_sensitivity.R" normalized sensitivity.json
Rscript --vanilla "$tools/contrast_direct.R" /path/to/R/library 1.6.1 normalized direct-gpl
python3 -B "$tools/contrast_qualify.py" --inputs normalized --jar /path/to/omicsmatic.jar \
    --output native-runs --report comparison.json --expect pooled --direct direct-gpl
```

To exercise the packaged R adapter as well, add `--original --release 1.6.1 --library /path/to/your/library` and use another fresh output directory. [Original runtime setup](ORIGINAL.md)
