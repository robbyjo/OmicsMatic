# Selected-pair IBD and HBD evidence

Supply a tab-separated file with the header `sample1` and `sample2`. Put the same sample in both columns for an HBD scan. Each unordered pair can appear once. The native reader uses every included VCF sample to calculate allele frequencies and linkage disequilibrium (LD), so changing the panel can change the result for the same pair.

```sh
java -jar omicsmatic-0.4.1.jar ibdseq score \
  --vcf cohort.vcf.gz --pairs pairs.tsv --chrom 22:20000001-20250000 \
  --out selected-pair-evidence
```

The native code uses the original r1206 `IbdScorer` for marker likelihoods and implements panel reading, LD pruning, selected-pair scoring, accumulation and endpoint trimming in Java. VCF positions are one-based. Supply sorted, diploid genotypes with GT as the first FORMAT field. The first eligible chromosome is processed by default. The second most frequent allele must have at least two observed copies by default. At a multiallelic site the other alleles are treated as alternatives to the selected allele when calculating that allele’s dosage. An observed allele in a partially missing diploid genotype contributes to the panel frequency. The pair’s evidence at a missing dosage is zero.

| Output file | Interpretation |
| --- | --- |
| `markers.tsv` | Selected allele, copy counts, frequency, pair dosages, LD status, raw and used log10 likelihood ratios, and current cumulative LOD for each pair and marker |
| `ld-filtered.tsv` | Markers flagged by the upstream major-allele dosage correlation rule |
| `segments.tsv` | IBD or HBD, inclusive trimmed coordinates, pre-trimming peak LOD, untrimmed coordinates and marker count across the retained interval |

A marker flagged for LD can still contribute negative evidence. A pair of opposite homozygotes retains its IBD contribution, and a heterozygote retains its HBD contribution. The scan adds each contribution at single-precision accumulator resolution. It starts a new candidate after the running sum reaches zero or becomes negative. A segment must meet the peak LOD threshold and span at least two marker indices after trimming. A zero-error model can yield negative infinity for incompatible genotypes. That value is preserved in the trace. [Original algorithm and archive](https://faculty.washington.edu/browning/ibdseq.html)

**If no segments pass**, inspect the requested region, eligible marker and sample counts, and the LOD and trimming settings in the output manifest. An empty segment table can be a valid outcome. **If an input fails**, verify sample IDs, VCF chromosome naming and GT encoding, then rerun with a new output path. The number of trace rows grows with the number of pairs times the number of eligible markers. Use `ibdseq detect` when the desired product is an all-pairs segment call set. [Original caller](ORIGINAL.md)

## Measured comparison

The comparison used 111 prespecified pair queries across 22 public human trios. Each profile covered 1,864 eligible loci and 206,904 marker contributions. The native results matched the publisher JAR on all 1,034,520 records, including allele identity, copy count, frequency, pair dosages, LD flag and raw and used LOD. Selected-pair segment coordinates and scores also matched the original output precision for all five profiles. The default profile had 5,121 missing pair–marker observations and retained discordant evidence at 21,015 LD-flagged observations. [Independent results](NATIVE-COMPARISON.json) · [Panel construction and limits](REVIEW.md)

| Profile | Markers excluded for LD | Selected-pair IBD segments | HBD segments |
| --- | ---: | ---: | ---: |
| Default | 1,692 | 23 | 0 |
| LD threshold 0.5 | 1,399 | 63 | 25 |
| Minimum segment LOD 1 | 1,692 | 77 | 15 |
| LD threshold 0.5, altered error model, minimum LOD 1, endpoint trim 0.6 | 1,399 | 68 | 81 |
| LD pruning disabled | 0 | 59 | 215 |

The private archive retains the full marker traces, direct-oracle output, caller segment files, per-run manifests and the comparison code. Its 61 files passed full readback. [Archive and restoration](NATIVE-RETENTION.json) · [Build and test record](BUILD.json)
