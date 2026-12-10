# Native UCSC bigWigMerge

`bigwig-merge` writes a headerless bedGraph from local full-resolution BigWig v4 tracks. The default sum preserves replicate signal in the original units. A mean across two replicates requires a subsequent division by two. P113 reports using bigWigMerge, deepTools and DESeq2 scaling factors to generate EU-seq gene tracks. Its exact merge inputs, flags and processing order are unspecified. [Paper evidence](STUDY-SOURCE-ROLES.json) · [Kent v479 source](https://github.com/ucscGenomeBrowser/kent/blob/864846249d1323e9d51366ea37d6b3684b0abc9b/src/utils/bigWigMerge/bigWigMerge.c)

```sh
java -jar omicsmatic.jar bigwig-merge --input replicate1.bw --input replicate2.bw --out sum.bedGraph
java -jar omicsmatic.jar bigwig-merge --input-list inputs.txt --max --threshold 0.5 --out max.bedGraph
java -jar omicsmatic.jar bigwig-merge -clip=10 -adjust=1 -threshold=0.5 replicate1.bw replicate2.bw adjusted.bedGraph
```

| Option | Behavior |
|---|---|
| `--input FILE` | Repeat in the desired addition order. Direct input requires two or more tracks. Each occurrence contributes, including repeated paths. |
| `--input-list LIST` | Repeat to append lists in order. Kent's positional form is `-inList LIST [LIST ...] OUTPUT`. Whitespace separates file names. A relative name is resolved from the working directory. A `#` token denotes a literal filename. A list can contain one or zero files. Use named `--input` options for individual paths with spaces. |
| `--clip D` | Cap each stored value from above before merging. The Kent default is 1.7 × 10³⁰⁸. |
| `--max` | Take the maximum of the zero baseline and every covering clipped record. Negative-only positions therefore have value zero. |
| `--adjust D` | Add D to each merged value, once, after combining equal runs. Default 0. |
| `--threshold D` | Print the adjusted value only when it is strictly greater than D. Default 0. A negative threshold or positive adjustment can expose uncovered spans. |
| `--out FILE` | New bedGraph in an existing writable directory. Coordinates are zero-based and half-open. Values follow C `%g` formatting with six significant digits. |

**Numerical behavior.** BigWig values are encoded as float32. The program promotes them to double and sums them in file order, including overlapping records, starting from zero at every base. Adjustment and rounding occur after joining consecutive bases with identical raw sums. Two adjacent output rows can consequently display the same text value. Reordering files can change a sum subject to cancellation. This is particularly relevant for tracks containing large positive and negative values.

**Coordinates and resources.** The chromosome dictionary is the union of the input dictionaries. Shared names must have the same lengths. Chromosome names follow Kent’s numeric ordering, for example chr2 precedes chr10. The merger reads the raw block index of each file, decodes raw signal sections in 65,536-base windows, and merges adjacent runs across window boundaries. It keeps an index and at most one cached decompressed block per input, plus the intervals touching the current window. Large numbers of simultaneous inputs may require a higher open-file limit. Merging writes directly to a temporary file alongside the requested output and publishes it after successful processing.

**Diagnostics.** An empty result succeeds with a warning. Check the threshold, adjustment and list contents. An assembly disagreement, unreadable format or existing output produces `FAIL2`. Permission failures produce `SKIP3`; restore read access to the inputs or choose a writable output directory. Use the original UCSC command for direct access to remote inputs. [Original runtime and comparisons](ORIGINAL.md)
