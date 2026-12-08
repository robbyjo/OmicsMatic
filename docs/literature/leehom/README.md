# leeHom for ancient human sequencing reads

leeHom trims adapter sequence and reconstructs overlapping paired reads. The native Java command evaluates candidate fragment lengths using both mate qualities, agreement within the overlap, and each read's match to its own adapter. The original command can invoke the separately installed historical C++ executable. Both accept single-end reads, paired FASTQ or BAM. [Method paper](https://doi.org/10.1093/nar/gku699) · [Upstream project](https://github.com/grenaud/leeHom)

## Select the study revision

| Study | Source evidence | Revision |
| --- | --- | --- |
| P025, Ranis and Zlatý kůň | The paper specifies v1.1.5 for adapter removal and merging. | `p025` or `1.1.5` for the Java kernel. [Study](https://doi.org/10.1038/s41586-024-08420-x) · [Tagged source](https://github.com/grenaud/leeHom/tree/v.1.1.5) |
| P071, Shimao | 156 surveyed BAM headers contain a direct record naming the `leeHomMulti` revision, adapters and chimera list. | `p071` or `fa36f20` for the Java kernel. [Study](https://doi.org/10.1038/s41586-025-09799-x) · [Recorded source](https://github.com/grenaud/leeHom/tree/fa36f20cd8720ebb596c155a8ea1bdd716a7e69e) |

The revisions share the fragment-length likelihood. They differ when choosing a consensus base at a disagreement. The Shimao revision scores both observed bases by rounded posterior Phred quality. Version 1.1.5 chooses the observation with higher input quality and uses a table for output quality. Both historical implementations use the C library random generator for ties. Java can replay its GNU/Linux behavior with `--seed N`. The native manifest records the applied seed. The original binaries seed from the clock and do not expose a seed argument.

## Run the authors' Altai benchmark

The following example uses the adapters in the authors' benchmark instructions. For a new dataset, use the adapters and library settings documented for that dataset.

```sh
java -jar omicsmatic-0.4.1.jar leehom process --revision p025 --seed 0 \
    --r1 rawAncientDNA.f1.gz --r2 rawAncientDNA.f2.gz \
    --adapter-forward AGATCGGAAGAGCACACGTCTGAACTCCAG \
    --adapter-reverse GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG \
    --ancient-dna true --out altai-native
```

`reads.fq.gz` contains merged fragments for paired input. The `reads_r1.fq.gz` and `reads_r2.fq.gz` files contain the two unmerged mates. Failed pairs and single reads have separate outputs. `report.tsv` contains the historical tally. To select the Shimao study's reported overlap and length thresholds, add `--min-overlap 11 --min-length 30`. The command writes the qualifying merged fragments to a separate `eligible-merged.fq.gz` or `eligible-merged.bam` file. The observed mate overlap is the span of the reconstructed fragment covered by both mates after key removal. For equal-length mates without a length prior, the historical candidate bound already requires at least 11 overlapping positions. The separate 30-base length selection was reported downstream in the paper.

The Shimao multithread driver attempts two increments of its FASTQ total per paired cluster. Its unsynchronized worker and writer can lose increments even with a single worker. Java reports the deterministic nominal tally for the chosen driver. Select it with `--driver multi` or `--driver single`. The native manifest also reports the number of input clusters. The multi FASTQ driver writes the full original R1 header for a merge and appends the mate suffix to each unmerged read's full original header. The single driver uses the normalized pair name.

For BAM, use `--bam reads.bam` and supply adjacent mates in read-name order. To run the original program, use `leehom original --help` for the selected revision's setup and verification options. Single-end mode accepts `--r1` alone. `--location` and `--scale` take the location and positive scale of the upstream lognormal fragment length prior. In that source mode partial overlaps are enabled, the internal match-count threshold is one, and the single-end trim cutoff is one.

## Measured results

On the authors' public Altai benchmark of 50,000 actual read pairs, both study revisions yielded 40,540 adapter-trimmed merges, 7,376 overlap extensions, 1,955 retained pairs and 129 adapter dimers or chimeras. With the Shimao 11 bp overlap and 30 bp length thresholds, 46,493 of the 47,916 merged products qualified. Each passing call was compared with an independently selected original output record, including its sequence and Phred string. [Native comparison](NATIVE-RESULTS.json) · [Benchmark references](ORIGINAL-REFERENCE.json)

Seven BAM comparisons checked all 212,287 output records and 96,797 eligible records for agreement with the original, including the stored integer type of the FF tag. [BAM comparisons](IO.md) · [Historical adapter and installation](ORIGINAL.md)

Additional controls used 4,000 of the same input clusters for each of the default, lognormal-prior, single-end, single-end default, key and Phred+64 configurations. The two default commands also reproduced the upstream 1.3.1 project's published first-15-record MD5 digests. Its earlier historical test commits contained different expected hashes, which are included in the comparison record with their exact revisions. [Upstream regression commands](https://github.com/grenaud/leeHom/blob/1828beb05548ccc4eb6766ac04b13b61f2cd3e6d/test/test.sh) · [Native comparison](NATIVE-RESULTS.json)

On deposited residual reads, Java and the original had identical decoded FASTQ outputs for 35 Ranis pairs (16 merges) and 195 Shimao pairs (all retained as pairs). The paper audit documents source-file checksums, additional residual runs, biological counting units, historical command settings and which raw mates were unavailable. [Paper-by-paper evidence](PAPERS.md) · [Private validation recovery](NATIVE-RETENTION.json)

## Warnings and required actions

**SKIP3** means a required input or runtime is unavailable. Restore the named file or install and configure the specified original release, then use a new output directory. **FAIL2** means a validation or calculation failed. Read `WARNINGS.md` for the affected input. Common checks include mate order, per-read sequence and quality lengths, Phred offset, and BAM alignment status. The historical likelihood tables have entries for Phred 0–63. The length-prior lookup covers fragment indices 0–999.
