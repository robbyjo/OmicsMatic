# Verification against the Broad Firehose BRCA release

The January 28, 2016 Firehose release provides two original GISTIC result sets for primary breast tumors. Broad used GISTIC 2.0.22 on SNP6 arrays and GISTIC 2.0.21 on low-pass sequencing. Eighteen of the 19 low-pass participant barcodes also occur in the SNP6 cohort when matched on the first three TCGA barcode fields. The two releases share zero full aliquot identifiers and use different marker sets. Agreement between their peaks describes overlap in partly shared cohorts. The original Broad analyses produced the G-scores, peak boundaries, and q-values used by these tests. [SNP6 report](https://gdac.broadinstitute.org/runs/analyses__2016_01_28/reports/cancer/BRCA-TP/CopyNumber_Gistic2/nozzle.html) · [Low-pass report](https://gdac.broadinstitute.org/runs/analyses__2016_01_28/reports/cancer/BRCA-TP/CopyNumberLowPass_Gistic2/nozzle.html) · [GISTIC output manual](https://broadinstitute.github.io/gistic2/)

| Native output check | SNP6 | Low-pass |
| --- | ---: | ---: |
| Tumors | 1,080 | 19 |
| Amplification / deletion peaks | 28 / 42 | 2 / 2 |
| Wide-peak gene entries | 3,034 | 853 |
| Thresholded and actual sample values | 151,200 | 152 |
| Score intervals | 93,366 | 287 |
| Significant / tested arms | 28 / 41 | 13 / 40 |

The independent reader compares the three original genomic intervals and their probe bounds for each peak, both reported q-values and every sample field. It verifies coordinates before joining the independently ordered genes table to the peaks. All arm flags use strict q < 0.25. An arm passing in both directions is counted once. All three native overlap modes were checked, including unpaired peaks and gene intersections. The two assays have five overlapping peak pairs using wide intervals, three using peak intervals, and seven using region intervals. The signed score SVG draws two paths per set of intervals, one for G-score and one for −log₁₀(q). Both the start and end coordinates and the numerical height of every interval were checked. [Original table and SVG checks](ORIGINAL-COMPARISON.json)

## What the numerical profiles establish

The SNP6 auxiliary archive contains full-resolution copy change for 1,080 tumors on 1,553,228 analyzed markers, stored as 182,602 runs in a sparse MATLAB matrix. The original cap was ±1.5 on the log₂-ratio scale. The saved matrix applies the transform `2 × (2^log₂ratio − 1)` and records linear copy change. The native profile uses these saved values directly. Amplification requires a value strictly above +0.1 and deletion a value strictly below −0.1. Mean amplitude is the mean absolute change among samples passing that direction's threshold. The original 117 repeated genomic positions retain their distinct marker identities.

An independent Python sum over the original compressed run indexes confirmed every cohort count, event count and frequency from the Java coordinate-based sweep. The largest absolute difference in mean amplitude was below 1.2 × 10⁻¹³ copy-change units. At the first marker of all 93,366 source intervals, the frequency and mean amplitude agreed with the original six-decimal release. Multiplying the two fields gives a value different from the published G-score in 93,363 intervals at a tolerance of 0.000002. Use the published G-score for that statistic. The separate `focal_input.seg.txt` omits broad components and gives different frequencies from the complete capped data. [Marker checks](ORIGINAL-MARKER.json)

**Interval summaries can hide within-interval variation.** The four original MATLAB figure files contain per-marker q curves, plotted as log₁₀(1 + [−log₁₀(q)]). Each reported interval's starting q value matches the archived curve at the source precision. In the SNP6 deletion plot, 9,010 interior markers differ from the value assigned to their interval. The largest difference is 0.02336 in −log₁₀(q). All SNP6 amplification values and all low-pass values match across the full plotted marker set. Use the original MATLAB curve for an exact interior-marker plotted value. For SNP6, the raw marker-level significance vector in `orig_stats.mat` also differs from the published GeneGISTIC deletion statistic at some starts. [Original figure checks](ORIGINAL-FIGURES.json)

## Restore and repeat

Run the following commands from the project root. Use a private working directory for the original sample tables and per-sample derived files. Python 3, NumPy, SciPy and h5py are required for the numerical comparisons. Java runs the packaged OmicsMatic artifact supplied with `--jar`. The two reference receipts list exact source URLs, sizes, SHA-256, immutable GCS generations and restoration commands. The original archives also have publisher MD5 files. [Primary sources](REFERENCES.json) · [Low-pass figure marker reference](ORIGINAL-FIGURE-REFERENCES.json)

```sh
umask 077
mkdir gistic-check
python3 tools/literature/gistic/original_references.py --refs gistic-check/refs --out gistic-check/publisher-check.json
python3 tools/literature/gistic/original_references.py --lowpass-auxiliary --refs gistic-check/refs --out gistic-check/lowpass-reference-check.json
python3 tools/literature/gistic/original_extract.py --refs gistic-check/refs --out gistic-check/input
```

Set `JAR` to the production JAR named by SHA-256 in the comparison receipts.

```sh
python3 tools/literature/gistic/original_compare.py --snp6 gistic-check/input/snp6 --lowpass gistic-check/input/lowpass --jar "$JAR" --work gistic-check/reports --out gistic-check/report-comparison.json
python3 tools/literature/gistic/original_figures.py --snp6 gistic-check/input/snp6 --lowpass gistic-check/input/lowpass --snp6-capped gistic-check/input/snp6-aux/*D.cap1.5.mat --lowpass-capped gistic-check/input/lowpass-aux/*D.cap2.mat --work gistic-check/reports --jar "$JAR" --out gistic-check/figure-comparison.json
python3 tools/literature/gistic/original_marker.py --capped gistic-check/input/snp6-aux/*D.cap1.5.mat --stats gistic-check/input/snp6-aux/*orig_stats.mat --scores gistic-check/input/snp6/scores.gistic --prepare gistic-check/marker-inputs --out gistic-check/marker-source.json
java -Xmx3g -jar "$JAR" gistic marker-profile --segments gistic-check/marker-inputs/segments.tsv --markers gistic-check/marker-inputs/markers.tsv --unit copy-change --amp-threshold 0.1 --del-threshold 0.1 --out gistic-check/marker-output
python3 tools/literature/gistic/original_marker.py --capped gistic-check/input/snp6-aux/*D.cap1.5.mat --stats gistic-check/input/snp6-aux/*orig_stats.mat --scores gistic-check/input/snp6/scores.gistic --native gistic-check/marker-output/marker-profile.tsv --jar "$JAR" --out gistic-check/marker-comparison.json
```
