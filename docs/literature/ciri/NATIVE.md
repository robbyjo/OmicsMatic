# Quantify circular RNA fragments from existing alignments

`ciri quantify` starts with the paired alignments produced by CIRIquant for one RNA library. It counts observed fragments supporting each back-splice junction (BSJ) and forward-splice junction (FSJ). Use the genome alignment, the corresponding circular-junction alignment and the candidate list from the same run. CIRIquant uses **1-based inclusive** start and end positions in its six-column candidate file. Keep the original chromosome names, identifiers and candidate order. [CIRIquant v1.1.3 counting source](https://github.com/bioinfo-biols/CIRIquant/blob/bc6739a7491a6712192af729a497e88fad8fe4c6/CIRIquant/circ.py)

```sh
java -jar omicsmatic-0.4.1.jar ciri quantify \
  --circles sample.bed --genome-bam sample.sorted.bam \
  --junction-bam sample_denovo.sorted.bam --out sample-counts
```

The default settings are a five-base anchor on each side of the BSJ, unstranded alignments (`--library-type 0`), and FSJ counting. Set `--library-type 1` for mate 1 on the reported circle strand or `2` for mate 1 on the opposite strand. The other mate uses the complementary strand. Use `--no-fsj true` when the upstream analysis suppressed FSJ counting. The Java implementation reads alignments in sequence and can work without BAM indexes. Preserve reference-header order in the junction BAM.

| Output | Interpretation |
| --- | --- |
| `junctions.tsv` | One row per circle with any retained BSJ or FSJ evidence. Select `reported=true` to recover the BSJ-positive rows emitted by the upstream GTF writer. |
| `bsj-fragments.tsv` | Deduplicated fragment names supporting each reported BSJ. These names belong to the input library. |
| `manifest.yaml` | Input SHA-256 hashes, mapped and total read denominators, circular read count, anchor, library type and number of mates overlapping multiple FSJ candidates. |
| `WARNINGS.md` | Recovery instructions for missing inputs (exit 3) or invalid alignments and assemblies (exit 2), plus any warnings from a successful run. |

A BSJ candidate must have a qualifying junction alignment and its mate on the same junction contig. The upstream genome-alignment tests can reject that candidate. The FSJ procedure tests aligned bases at the two candidate boundaries and resolves overlaps before collapsing read names to fragments. In the event of competing FSJ assignments, the implementation reproduces the default 64-bit CPython 2.7 candidate iteration order used by v1.1.3. The manifest reports how many mates had competing candidates. Changing the input candidate order or enabling a different hash seed in the original runtime can change which circle receives such a fragment.

The junction ratio is `2 × BSJ / (2 × BSJ + FSJ)`. Abundance per million mapped reads is `2,000,000 × BSJ / mapped_reads`. The TSV keeps full numerical precision. The upstream GTF reports three decimals for the ratio and four for abundance. This operation covers uncorrected quantification. Use the original workflow for FASTQ alignment and its GTF annotation. [CIRIquant method](https://doi.org/10.1038/s41467-019-13840-9)

## Results on measured human RNA

We compared 750,000 paired-end reads from each of two HEK293 libraries against the full hg19 chromosome 1 reference. With the default settings, the rRNA-depleted library had 84 reported circles supported by 89 BSJ and 396 FSJ fragments across all candidates. The RNase R-treated library had 285 reported circles, 397 BSJ fragments and 334 FSJ fragments. Native and original results agreed on every per-circle count, junction ratio, normalized abundance, and BSJ fragment membership in all ten library/setting comparisons. Both default runs also matched the original end-to-end GTFs at their published precision. [Numerical results](NATIVE-COMPARISON.json) · [HEK293 study](https://doi.org/10.1038/ncomms12060)

Using library type 1 gave zero retained BSJ fragments in both measured libraries in both implementations. The default profiles had 38 and 83 mates with competing FSJ candidates, respectively. These cases exercise both the strand warning and the original candidate-order tie break. The study-wide cortex prevalence and eQTL analysis are described in the [paper audit](PAPERS.md).
