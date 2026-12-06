# NanoSeq somatic mutations in duplex sequencing

Use the matched normal sample, the tagged duplex library, and the same reference build for alignments, masks and coordinates. These commands implement read-bundle preparation, regional site tables, substitution and indel calling, and numerical postprocessing. Run `nanoseq --help` from the OmicsMatic JAR for the full command list. The comparative reference is cancerit/NanoSeq release 3.5.5, commit `fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7`. Its Python driver displays 3.5.4 when asked for the version. [Pinned upstream source](https://github.com/cancerit/NanoSeq/tree/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7)

## Run a whole library

```sh
omicsmatic nanoseq run-original --normal normal.bam --duplex duplex.bam --reference genome.fa \
  --snp-mask SNP.sorted.bed.gz --noise-mask NOISE.sorted.bed.gz --threads 4 --jobs 4 --out library
```

The original 3.5.5 driver computes coverage, partitions the requested contigs across jobs, constructs duplex site tables, runs both callers and gathers the original postprocessing products. `--call-types substitutions` or `--call-types indels` selects a single caller. The default is both. `--include` and `--exclude` accept the driver's comma-separated contig patterns. `--exclude-bed` accepts gzipped BED intervals to remove during partitioning. Supply `--genome-contexts` for a custom trinucleotide opportunity table. The number of jobs must be between one and the number of threads. BAM inputs to this driver need BAI indices, CRAM inputs need CRAI indices, and the selected contigs must agree in length and order with the reference and the two alignment headers.

For a whole library, `--parameters` accepts **three tab-separated columns** per row. The first is the stage (`cov`, `part`, `dsa`, `var` or `indel`), the second is an original numeric switch, and the third is its value. For example, `var<TAB>-c<TAB>0` changes the substitution clipping threshold only. The regional commands below use two-column parameter files. Each stage writes its own command log and settings. Final output includes the original indexed VCFs, effective coverage, caller CSVs and the upstream burden tables when substitutions are enabled.

**Check event counts in the VCFs.** An original test with no substitutions produced a misleading variant count in the release's `summary.txt`. The same summary also counts distinct read-bundle records separately at a shared genomic site. Use the final calls to count genomic events, and the detailed tables for observation counts and mutation burdens. Full-library and regional denominators depend on the genomic span and filters. [Original driver](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/python/runNanoSeq.py)

**Preserve the partition count when reproducing corrected burdens.** The original caller returned seven substitution observations and 2,319 unmasked opportunities with both one and two partitions. The original context correction yielded rates of 0.00158903 and 0.00201624, respectively, on that constructed control. The order of first-observed contexts can change with partitioning, and the original R computation pairs opportunity vectors by position. Record `--jobs`, compare the raw counts, and inspect the full context tables before interpreting corrected-rate differences. [Original workflow comparisons](ORIGINAL.md)

## Run a region

For the original commands, install the NanoSeq executables on Linux and put their bin directory on PATH or pass `--runtime-dir DIR`. The adapter also accepts `NANOSEQ_BIN`. Build the pinned checkout using the upstream installation instructions. The indel stages additionally use Perl, File::Which, Capture::Tiny, R, deepSNV, vcfR, GenomicRanges, Rsamtools, MASS, samtools, bcftools, bgzip, tabix, gzip and zcat. Use `--timeout-seconds N` when a runtime limit is needed for each external program. [Upstream installation and examples](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/README.md)

The example below uses the inputs and interval from the first released software control. Run the commands from a shell where `omicsmatic` invokes the project JAR. Each output directory must be new.

```sh
omicsmatic nanoseq site-table-original --normal normal.bam --duplex duplex.bam \
  --reference hs37d5.fa --snp-mask SNP.sorted.bed.gz --noise-mask NOISE.sorted.bed.gz \
  --region 1 --begin 1000000 --end 1005000 --base-quality 30 --out sites

omicsmatic nanoseq call-substitutions-original --sites sites/sites.bed.gz \
  --parameters substitution-settings.tsv --out substitutions

omicsmatic nanoseq call-indels-original --sites sites/sites.bed.gz --normal normal.bam \
  --duplex duplex.bam --reference hs37d5.fa --out indels

printf '%s\n' substitutions/variants.var > partitions.txt
omicsmatic nanoseq collect-calls --calls partitions.txt --out tables
omicsmatic nanoseq burden --variants tables/variants.csv --contexts tables/pyrvsmask.csv \
  --burdens tables/burdens.csv --out burden
```

- **Intervals and masks.** Both DSA endpoints are zero-based and inclusive. The DSA `--base-quality` option applies to matched-normal bases (`-Q`), while `--mapq` applies to duplex read mapping quality (`-M`). Supply a FASTA index, BAM or CRAM indices and a tabix index beside each compressed mask. A compressed FASTA also needs its `.gzi` index. DSA checks the original preprocessing headers by default. Selecting `--skip-bam-checks true` bypasses the original DSA header tests and records a warning. OmicsMatic still checks that the selected contig has the same ordinal in both alignments and matches the FASTA length. Omitting either mask also writes a warning.
- **Substitution filters.** `call-substitutions-original` invokes the C++ `variantcaller`. Its standalone defaults differ from the Python workflow's defaults, including minimum alignment score difference and normal coverage. To reproduce an analysis, supply the explicit thresholds from the authors' release and study. Each TSV line has a short switch, one tab and a numeric value. For the released example the settings are `-a 50, -c 0, -n 3, -m 5, -x 5, -b 5, -d 2, -f 0.9, -i 1, -p 0, -q 60, -r 144, -v 0.01`. The two outputs are `variants.var`, which contains observations and aggregate records, and `coverage.bed.gz`. [Released caller example](https://github.com/cancerit/NanoSeq/blob/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/test/run2)
- **Indel filters.** The three original Perl and R stages select duplex candidates, call indels in their read bundles and check the surrounding matched normal. The wrapper uses the Python driver's indel defaults for read-bundle size, end trimming and maximum normal variant fraction. The supported TSV keys are `-rb -t3 -t5 -mc -vaf -a -c`. Check the final FILTER field in `indels.filtered.vcf.gz` and its tabix index. Multiple read bundles can support the same genomic event.
- **Read-bundle preprocessing.** Use `tag-bundles-original --bam FILE --out NEW` on an appropriately prepared sorted alignment with the original barcode and duplicate tags. Use `sample-bundles-original --bam FILE [--min-reads N] --out NEW` to select the original representative reads. Each command writes `bundles.bam`. Index that BAM before regional analysis. For library efficiency use `efficiency --duplex MERGED.bam --dedup DEDUP.bam --reference-index genome.fa.fai [--panel targets.bed] --out NEW`. The numerical metrics and original file conventions are described in the [native methods](NATIVE.md).
- **Multiple partitions.** Put one caller file per line in the manifest, in the original partition order. Relative paths resolve against the manifest directory. Collection preserves all repeated mutation observations, all seven original CSV headers and the order of the rows. Native burden estimation uses the source's mask flags, context ordering, and duplicate handling. Check the reported coverage denominators before comparing tissues. [Native numerical methods](NATIVE.md)

## Warnings and recovery

**SKIP3** identifies a missing file, index, executable, interpreter, or package. Supply the listed dependency and rerun with a fresh output directory. **FAIL2** means an input was invalid, an original program failed, a required scientific output was missing, or a numerical precondition failed. Read `WARNINGS.md` and the named program's stderr. An existing output directory is preserved. Failed and skipped analyses publish their diagnostics without partial call tables.

**A zero-call result can be valid.** Inspect coverage, masking, matched-normal depth, bundle counts and filter settings. Empty burden categories and zero opportunities can make a corrected estimate or interval undefined. The native method records these outcomes. Successful runs with warnings also print them to stderr and save them in `WARNINGS.md`. [Paper evidence and controlled-data limits](PAPERS.md)
