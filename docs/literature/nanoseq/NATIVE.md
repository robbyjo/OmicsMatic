# Native NanoSeq 3.5.5 analysis

## Mutation burden and SBS96

```sh
java -jar omicsmatic.jar nanoseq burden \
  --variants calls/variants.csv \
  --contexts calls/pyrvsmask.csv \
  --burdens calls/burdens.csv \
  --out burden
```

Use the three CSVs from the same ordered NanoSeq call collection. They may be gzip-compressed with a `.gz` suffix. For each variant row the calculation reads `chrom`, `chromStart`, `pyrsub` and `ismasked`. A pyrimidine-oriented substitution has the form `ACA>G`. The opportunity table supplies `pyrcontext,ismasked,count`, and the burden table supplies `ismasked,isvariant,count`. An unmasked reference category is required. Generate missing source tables from retained caller outputs with `nanoseq collect-calls`. [Original collection and CSV headers](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/python/runNanoSeq.py#L1088-L1155)

| Result in the output directory | Interpretation |
| --- | --- |
| `mut_burden.tsv` | Observed and genome-corrected mutation counts and rates, with two-sided 95% Poisson limits. Every unmasked variant observation counts, including repeated substitutions at the same site. The denominator is the sum of unmasked trinucleotide opportunities. The correction scales each channel by the reciprocal of its observed-to-genomic context ratio. The corrected interval uses the observed count limits multiplied by the corrected-to-observed burden ratio. |
| `obs_burdens.pre_vs_post_masking.tsv` | Original row `masked` uses calls after mask exclusion. Row `unmasked` uses all calls. Both denominators are reference plus variant counts from `burdens.csv`. |
| `trint_counts_and_ratio2genome.tsv` | Counts and observed-to-genomic frequency ratios for 32 pyrimidine contexts. |
| `trint_subs_obs_corrected.tsv` | Counts and genome-corrected weights in the original SBS96 channel order. The first occurrence of each chromosome, start and substitution defines its mask. Each surviving site contributes once. |

The two profile files are generated when `burdens.csv` reports a positive unmasked variant count. Like R's `write.table(row.names=TRUE, col.names=TRUE)`, each header names the numeric fields and the first field of each data row carries its row label. The totals and 95% limits in the burden outputs are distinct from the deduplicated SBS96 profile. [Original site selection](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/R/nanoseq_results_plotter.R#L118-L159) · [Source of the 32- and 96-channel profiles](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/R/nanoseq_results_plotter.R#L371-L427) · [Source of the repeated-call burden and mask summaries](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/R/nanoseq_results_plotter.R#L450-L569)

The default genomic background is the human count vector distributed with version 3.5.5. Supply `--genome-contexts counts.tsv` to use another background. The input is a headerless TSV with one canonical context and its nonnegative absolute genomic count per row, all 32 contexts, and a total of at least 1,000,000. Version 3.5.5 compares two vectors by position. The first follows the first appearance of each unmasked context in the sample CSV, then appends missing contexts with zero opportunities. The second always follows the release's genomic order. Keep the caller's row order when combining chunks. The command warns if the two orders differ. [Original reference counts and input checks](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/R/nanoseq_results_plotter.R#L54-L81)

**Interpretation of warnings.** With zero variants, the observed upper 95% count limit is 3.6888794541 and the observed rate limit divides this by the opportunity total. The corrected interval is undefined at zero observed burden. Zero coverage for a context can also produce `NA` or `Inf`. Check the context opportunities and the supplied genomic background. The native numerical stage writes these values directly. On inputs with nonfinite plot limits the original R graphics stage may stop before saving the same tables.

## Sequencing efficiency and duplicate rate

```sh
java -jar omicsmatic.jar nanoseq efficiency \
  --duplex merged-tagged.bam --dedup deduplicated.bam \
  --reference-index reference.fa.fai --out efficiency
```

Supply the merged BAM carrying `RB:Z` read-bundle tags and its matched deduplicated BAM. An optional `--panel targets.bed` accepts nonempty zero-based, half-open BED intervals. The Java stage streams the SAM or BAM and uses the first contig named by the supplied FASTA index. For CRAM, convert with the matching reference before running the native command. The output contains `efficiency.tsv` with the original metric labels and `bundles.tsv` with each bundle's tag, reverse second-mate count and reverse first-mate count, sorted by its tag.

- `DUPLICATE_RATE` is the difference between eligible merged and deduplicated alignment counts divided by the merged count. With a panel, the numerator and denominator use alignments overlapping at least one panel interval. `NUM_READS_SEQUENCED` always counts across the whole file. As in the upstream samtools command, the inclusion mask is 2 and the exclusion mask is 2828. These flags retain the duplicate bit. [Original whole-genome and panel counts](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/perl/efficiency_nanoseq.pl#L90-L132)
- `EFFICIENCY` uses bundles on the first FAI contig. Panel overlap also applies when a panel is supplied. The upstream filters require flag 146 for reverse second mates or 82 for reverse first mates, alongside the same exclusion mask. An `OK_RBS(2+2)` bundle has at least two reads in each orientation. `TOTAL_READS_IN_RBS` doubles the sum of the two reverse-mate counts. The original calculation divides 300 times the number of OK bundles by 150 times the reported total reads in bundles. The Perl stage obtains that denominator from R console output, whose rounding can affect large counts. [Original bundle counting](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/perl/efficiency_nanoseq.pl#L135-L179) · [Original efficiency calculation](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/perl/efficiency_nanoseq.pl#L212-L236)
- `READS_PER_RB` caps each orientation at ten before taking the mean of their sum. `F-EFF` estimates excess single-orientation bundles for sizes four through ten, with larger bundles included at ten. A negative value is possible. If no bundle reaches size four, this value is undefined. For sampled insert GC measurements, `GC_BOTH`, `GC_SINGLE` and plots, use the upstream efficiency program with the original genome sequence. [R metrics and sampling](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/R/efficiency_nanoseq.R#L67-L162)
