# Yak parental k-mers and assembly phasing

Use `yak count` to build a parental YAK2 database and `yak trioeval` to measure switch and Hamming error in an assembled child. Both run in Java. For an installed upstream executable, use `count-original` or `trioeval-original`. Each command takes a new output directory and writes a manifest with input and result checksums.

## Count paternal and maternal reads

```sh
java -jar omicsmatic.jar yak count --reads paternal.fastq.gz --k 31 --out father
java -jar omicsmatic.jar yak count --reads maternal.fastq.gz --k 31 --out mother
```

These commands produce `father/counts.yak` and `mother/counts.yak`. Use one input stream per parent. Supply all of a parent's reads in that stream, including both mates when applicable. Each sequence and each ambiguous base breaks the rolling k-mer. FASTA and FASTQ may span multiple lines and may be gzip-compressed. Counts saturate at 1,023. The stored database uses the same ten-bit counters and hash buckets as the two study-era Yak builds. Bucket capacity and entry order can vary between implementations.

Default counting retains every observed key at k=31 with 10 prefix bits. A positive `--bloom-bits B` enables upstream's two-pass procedure. For B=27 the filter occupies 16 MiB, and for B=37 it occupies 16 GiB, in addition to the hash tables. The first pass selects candidates and the second pass counts their occurrences, retaining counts of at least two. By default both passes read the same file. `--recount-reads FILE` supplies a different **second pass** when that is the intended experiment. A second FASTQ mate belongs in the parent's combined input stream. The default number of Bloom hashes is four. Filters below one 512-bit block per prefix follow Yak’s all-candidates behavior. For genome-scale counts, provision enough memory for both parent tables or use an upstream executable sized for the workload.

## Evaluate the assembled child

```sh
java -jar omicsmatic.jar yak trioeval --paternal father/counts.yak --maternal mother/counts.yak --assembly child.fa.gz --errors true --out phased
```

Both parent databases must use the same k and prefix length. A k-mer votes for a parent when its count in that parent reaches `--mid-count` (default 5) and the other parent has no marker passing `--min-count` (default 2). Two consecutive matching endpoints are required by default. Set `--min-streak` to change that minimum. For each accepted run of length L in k-mer endpoints, Yak counts ceil(L/k) votes. Each retained adjacent pair of votes contributes one transition.

| Record in `trioeval.tsv` | Interpretation |
| --- | --- |
| S | Contig, paternal and maternal votes, four directed transition counts, length in bases. The r66 header labels both parental vote fields `#patKmer`. The second counts maternal votes. |
| E | Position printed by r66 at the exclusive end of a run supporting a switch. Enabled with `--errors true`. |
| F | Parent (1 paternal or 2 maternal), upstream start/end coordinates and number of accepted streaks. r66 can print an end coordinate one greater than sequence length. Disable with `--fragments false`. |
| W | Switch transitions divided by all transitions within eligible contigs. |
| H | Sum of the minority-parent votes per eligible contig divided by all votes on those contigs. Eligibility requires at least two votes. |
| N | Total paternal votes, total maternal votes, and the smaller total divided by their sum. Includes single-vote contigs. |

The three rates are fractions. Multiply by 100 to express them as percentages. An undefined denominator produces the original Linux spelling `-nan`. Keep paternal and maternal labels consistent across the run when interpreting their totals.

## Original runtime

```sh
java -jar omicsmatic.jar yak count-original --executable /path/to/yak --reads parent.fastq.gz --bloom-bits 27 --threads 4 --out original-parent
java -jar omicsmatic.jar yak trioeval-original --executable /path/to/yak --paternal father/counts.yak --maternal mother/counts.yak --assembly child.fa.gz --errors true --threads 1 --out original-phasing
```

The executable may also be supplied through `YAK_EXECUTABLE` or on PATH. `count-original` accepts `0.1-r56` and `0.1-r66-dirty`. `trioeval-original` requires the r66 record format. The unmodified r66 source prints the literal suffix `-dirty`. Use one original thread to compare the order of error and fragment records. For larger runs, multiple original worker threads may interleave those records. The native evaluator emits them deterministically. The [official Yak repository](https://github.com/lh3/yak) contains the build instructions. [r66 source](https://github.com/lh3/yak/tree/4bdd51dd6e5a765e8eb46721c3cef2a318c170bc) · [v0.1 source](https://github.com/lh3/yak/tree/76db8e84c8435dd0aa18c93e06e85bcc0728ba72)

## Warnings and recovery

| Status | Action |
| --- | --- |
| **SKIP3** | A required file or compatible executable is unavailable. Restore the specified input or install the pinned Yak revision, then rerun in a fresh output directory. |
| **FAIL2** | Read `WARNINGS.md` and, for original runs, `yak-stderr.log`. Check FASTQ quality lengths, complete parental databases, matching k and prefix length, memory and timeout. Correct the input or setting and use a fresh output directory. |
| **Completed with warnings** | A zero denominator means the supplied data yielded insufficient parental information for that rate. Check parental identity, sequencing coverage and the minimum thresholds. For k of 32–63, upstream uses a non-invertible hash and counts can include collisions. |

The papers used Yak in different ways. The mouse assembly study built parental databases and measured switch/Hamming error. The human study supplied parental counts to Hifiasm for three trios. The child assemblies and phasing algorithms have distinct provenance. [Mouse study](https://doi.org/10.1038/s41588-025-02367-z) · [Human study](https://doi.org/10.1016/j.ajhg.2024.06.007)
