# MethylDackel for human bisulfite sequencing

The KDM2A study aligned reads using BWA-meth, marked duplicates, and called methylation with MethylDackel. Its environment pins MethylDackel 0.5.2, linked against HTSlib 1.11. Its workflow runs default CpG extraction and requests a text table from `mbias`. The greater-than-30× coverage criterion applies downstream. [Study](https://doi.org/10.1016/j.ajhg.2025.12.004) · [Paper evidence](PAPERS.md) · [Original 0.5.2 release](https://github.com/dpryan79/MethylDackel/tree/8d1a77e2200807e4f8306fd89f70b2367d5789f1)

## Run the study’s original operations

```sh
omicsmatic methyldackel original-extract --reference human.fa --bam marked.bam --out calls
omicsmatic methyldackel original-mbias --reference human.fa --bam marked.bam --out bias
```

Supply a matching indexed FASTA and a coordinate-sorted, indexed alignment file. The six-column CpG bedGraph gives contig, zero-based start, exclusive end, integer percent methylation, methylated count and unmethylated count. M-bias reports counts by read position. The toolbox also exposes original `mergeContext` and `perRead` through the local executable. [Runtime and installation](ORIGINAL.md)

The public human checks use GM12878 alignments from the earlier BWA-meth qualification. Restore the original alignments and matching reference when rerunning a comparison. [Source alignment recovery](../bwa-meth/ORIGINAL-RETENTION.json) · [Reference versions and generations](ORIGINAL-REFERENCES.json)

## Summarize methylation in Java

```sh
omicsmatic methyldackel regions --calls calls/calls_CpG.bedGraph --regions regions.bed \
    --min-depth 31 --out regional-rates
omicsmatic methyldackel merge-context --reference human.fa --calls calls/calls_CpG.bedGraph \
    --out strand-merged
omicsmatic methyldackel per-read --reference human.fa --bam marked.bam --out read-level
```

`regions` gives eligible calls and counts, the pooled methylated fraction, the mean site fraction, and the mean of the integer percentages. High-depth sites contribute more to the pooled fraction. Depth 31 expresses the paper’s greater-than-30 boundary for integer counts. The paper leaves the averaging formula unspecified. An empty region retains its identity and has missing rates. `merge-context` combines counts for symmetric CpG and CHG cytosines from the local reference sequence. [Native count and region operations](NATIVE.md)

`per-read` writes five headerless columns in `reads.tsv` giving the read name, chromosome, zero-based alignment start, percent CpG methylation and number of informative bases. Mates contribute separate rows. A percentage of 0.0 with zero observations denotes an uninformative read. Default MAPQ and base-quality thresholds are 10 and 5. A 1-based inclusive `--region` selects alignments starting inside the interval. `--require-flags` applies the 0.5.2 implementation’s any-bit test. `--ignore-flags` excludes any matching bit. Supply native masks as decimal integers. The 0.5.2 executable reads an argument beginning with 0x as decimal zero. For example, use 3328 to apply mask 0xD00. For Bismark the native reader uses the genome-conversion tag XG. Untagged reads use the directional-library flag convention. [Release source](https://github.com/dpryan79/MethylDackel/blob/8d1a77e2200807e4f8306fd89f70b2367d5789f1/perRead.c)

**Base quality can change the per-read result.** Default `--quality-mode source` advances past a low-quality base and evaluates the next base without a second quality test, as in 0.5.2. Java counts only bases inside the read and reports terminal low-quality events. `--quality-mode strict` tests every aligned base independently and uses the full reference span. In 8,069 public GM12878 chromosome 21 alignments passing the default thresholds, the source and strict traversals counted 8,523 and 8,429 informative CpG observations respectively. The resulting table differed on 74 alignments. [Native and original per-read checks](PER-READ-COMPARISON.json)

**Warnings and recovery.** Check stderr, `WARNINGS.md` and `analysis-status.json`. Exit 3 identifies a missing prerequisite. Restore the indicated file or index, or configure the local MethylDackel 0.5.2 executable. Exit 2 identifies invalid inputs or a failed execution. Check the assembly, contig lengths, sort order, count format and options, then retry in a fresh directory. [Build and tests](BUILD.json)
