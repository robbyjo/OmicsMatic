# leeHom BAM and FASTQ record handling

Native processing reads FASTQ records in input order. For paired FASTQ, supply R1 and R2 files with matching records. For BAM, place the two records in each cluster next to each other, in either mate order. The first/second flags determine sequencing direction. The second encountered BAM record supplies the successful merge’s auxiliary tags. Successes, retained pairs and failed pairs appear in `reads.bam`. Separate FASTQ streams record those three outcomes. [Commands](README.md) · [Historical serial driver](https://github.com/grenaud/leeHom/blob/31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0/src/leeHom.cpp) · [Historical multi driver](https://github.com/grenaud/leeHom/blob/fa36f20cd8720ebb596c155a8ea1bdd716a7e69e/src/leeHomMulti.cpp)

Use `--keep-original true` to reproduce duplicate handling. The serial BAM driver emits the merged read, then both original mates flagged duplicate. The multi driver emits the merged read, followed by duplicate-marked copies of the first encountered mate and the merged read. In single-end BAM mode both drivers write a duplicate of the original immediately before a shortened read. The merge flags `FF` are signed 32-bit BAM integers in source outputs. The historical BamTools reader silently discards an earlier unsigned `FF` value when updating this flag. Native output preserves this encoding for reuse by leeHom. [Pinned flag code](https://github.com/grenaud/leeHom/blob/31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0/src/MergeTrimReads.cpp)

**Aligned input requires `--allow-aligned true`.** In changed records historical leeHom clears the alignment start and map quality, but retains fields such as CIGAR and the reference ID. Realign modified reads before coordinate-based analyses. A failed key or dimer is marked QC-failed with the reason in `ZQ`. A missing or out-of-order BAM mate causes **FAIL2**. Supply adjacent name-matched pairs and retry in a fresh output directory. Missing input causes **SKIP3**. Restore it from its pinned source. [Reference restoration](BAM-REFERENCES.json)

## Measured human BAM records

The Altai benchmark contains 50,000 public paired clusters. The single-ended panel preserves each measured R1 sequence, quality string and original non-flag tags. The reverse-order control uses 2,048 measured pairs, switches their encounter order and adds distinguishable template tags. The independently collected HG00096 panel contains 1,162 complete, mapped 1000 Genomes pairs from GRCh37 chromosome 20, positions 10,000,000–10,050,000. [Altai sources and restoration](ORIGINAL-REFERENCE.json) · [1000 Genomes source, exact extraction and pinned restoration](BAM-REFERENCES.json)

| Profile | Input clusters | Original BAM output records | Source outcome |
| --- | ---: | ---: | --- |
| Altai, Ranis serial | 50,000 | 52,084 | 40,540 trimmed merges, 7,376 overlap merges, 1,955 kept pairs and 129 dimers |
| Altai, Shimao multi | 50,000 | 52,084 | Same four category counts with the Shimao consensus calculation |
| Altai R1, serial with duplicate originals | 50,000 | 89,588 | 39,588 trimmed single reads, 10,276 kept and 136 dimers |
| Reverse encounter order, serial | 2,048 | 6,054 | 1,958 merges, 83 kept pairs and 7 dimers |
| Reverse encounter order, multi | 2,048 | 6,054 | 1,958 merges, with historical multi-driver duplicate copies |
| Mismatched library keys, serial | 2,048 | 4,096 | All 2,048 clusters failed the library key |
| Mapped HG00096, serial | 1,162 | 2,327 | 3 overlap merges, 1,123 kept pairs and 36 dimers |

All 212,287 full BAM records matched the pinned original binaries. They contained 15,718,436 bases and the corresponding Phred scores. All seven source reports matched. The comparison used decoded records in their emitted order. It included identifiers, every nucleotide and Phred score, all alignment and mate fields, all tags, the physically stored type of `FF` and the reference dictionary. Each input SHA-256 was checked before and after both runs. The original clock was fixed at Unix time 946684800 with zero microseconds so consensus ties could be compared against native seed zero. [Machine-readable comparisons](BAM-COMPARISON.json)

The P071 study filter operates after the source merge decision. For each reconstructed fragment, the verifier calculated the overlap of the two observed read spans independently, then selected merged fragments with overlap at least 11 bp and length at least 30 bp. Each historic release had 47,916 Altai merges. The study thresholds admitted 46,493. All 250 overlaps below 11 bp were also shorter than 30 bp. The five paired selection profiles supplied 96,797 eligible records for an independent fieldwise comparison. [Comparison script](../../../tools/literature/leehom/bam_compare.py) · [Study results](PAPERS.md)

Original and native headers identify their respective programs. BGZF compression, header program records and ordering of auxiliary tags can differ. The catalog retains the aggregate comparisons and reference generations. Recreate the disposable verification outputs with the pinned releases and the input preparation, run and comparison scripts. [Prepare inputs](../../../tools/literature/leehom/bam_inputs.py) · [Run comparisons](../../../tools/literature/leehom/bam_run.py)
