# SyRI assembly comparison and inversion filtering

Use `syri` to compare chromosome-level assemblies, identify syntenic and rearranged regions, and call local sequence variation. The pipeline accepts FASTA assemblies or an existing minimap2 EQX alignment and produces the original SyRI table, VCF and summary. A Java command filters the inversion calls and records every decision. [SyRI documentation](https://schneebergerlab.github.io/syri/) · [Original software](https://github.com/schneebergerlab/syri/tree/ebd0f832e0df33398306f1b65f86801090c1ed49)

## Install the upstream runtime

The grape and mouse studies used SyRI 1.6.3. The qualified Linux x86-64 environment also contains minimap2 2.21-r1071, samtools 1.10 and Python 3.9. On the authorized host use `$HOME/.local/opt/omicsmatic/syri-1.6.3`. For another Linux x86-64 installation, supply a new destination to micromamba. The explicit environment file pins all 79 package archives and their MD5 checksums. [Environment lock](literature/syri/environment-linux-64.explicit) · [Upstream installation instructions](https://schneebergerlab.github.io/syri/install.html)

```sh
micromamba create --yes --prefix "$HOME/syri-1.6.3" \
  --file docs/literature/syri/environment-linux-64.explicit
"$HOME/syri-1.6.3/bin/syri" --version
```

## Call genomic differences

```sh
java -jar omicsmatic-0.4.1.jar syri --method call \
  --reference reference.fa --query query.fa --home "$HOME/syri-1.6.3" \
  --threads 3 --out comparisons
```

Use uncompressed chromosome-level FASTA files with consistent sequence orientation and chromosome identities. OmicsMatic runs minimap2 with `-a --eqx -x asm5 --cs -r2k`, streams SAM to samtools sort, indexes the BAM and invokes the original SyRI caller with CIGAR-based variant calling. This alignment profile follows the mouse study. Alternatively, supply `--alignment aligned.sam` or `--alignment sorted.bam` from your own alignment. The prealigned operation requires SyRI. It accepts the reference and query FASTA files used to create that alignment. The default seed is 1, the thread limit is 2 and the per-stage timeout is 7,200 seconds. [Mouse methods](https://doi.org/10.1038/s41588-025-02367-z) · [Upstream BAM and SAM options](https://schneebergerlab.github.io/syri/example.html)

Successful runs publish `results/syri.out`, `results/syri.vcf` and `results/syri.summary`. SyRI distinguishes parent rearrangements from component alignments and nested changes. For an inversion count use records whose annotation type is exactly `INV`. The manifest records the arguments, input hashes and analysis status. Runtime logs are retained beside it.

## Filter inversion calls in Java

```sh
java -jar omicsmatic-0.4.1.jar syri --method inversions \
  --calls comparisons/results/syri.out --l1-bed reference-L1.bed \
  --min-exclusive 1000 --out inversion-review
```

The Java operation also works on an original `syri.out` file, with optional gzip compression. It accepts reference coordinates that are 1-based and inclusive in SyRI and writes a zero-based, half-open BED. By default it retains inversions longer than 1,000 bp. A supplied L1 BED activates the paper’s threshold of at least 95% reference interval coverage for exclusion. Overlapping annotation records count once. Use a BED containing just L1 models for the matching assembly. The chromosome names must match verbatim. To apply manual review decisions, pass one excluded SyRI inversion ID per line with `--exclude-ids file.txt`. An unknown ID fails the operation so a review list cannot silently be applied to an incompatible call set.

`results/inversions.tsv` shows every inversion, its length, its L1 coverage and every reason for exclusion. `results/retained.bed` contains the selected intervals. An analysis with zero inversions produces a header-only audit and an empty BED. Preserve the dotplots and selection decisions when applying the original study’s manual repeat and alignment-quality review.

**Warnings and required actions**

- **Exit 3 means the call was skipped.** Install the supplied environment, verify that its binaries run, and pass its prefix with `--home`. When installation is unavailable, retain the warning and skip that analysis. Native inversion filtering can run with an existing SyRI call table on any supported OmicsMatic JVM.
- **Exit 2 means the attempt failed.** Inspect standard error, `WARNINGS.md`, `syri.log` and the available stage logs. Check the reference/query order, EQX alignment, chromosome orientation and writable output destination. Choose a new output directory for the retry. A failed attempt publishes no result files.
- **Missing L1 annotation changes the selection.** Omitting `--l1-bed` skips the coverage filter and writes `NA` in the audit. If an inversion chromosome has no intervals in the supplied BED, its coverage is zero and a warning identifies the chromosome. Check the reference version and names before interpreting those calls.
- **An alignment can hide rearrangements.** In a two-chromosome control, the mouse study’s minimap2 profile missed a known 60-kb inversion and a 65-kb interchromosomal transfer. Both original and packaged SyRI then reported zero events of those types. With independently checked exact-match blocks covering the two events, SyRI recovered all four breakpoints on both genomes exactly. OmicsMatic warns when SyRI receives no inverted alignments. Inspect the split alignments and use `--alignment` to supply validated blocks for breakpoint-sensitive analyses.
- **Published count discrepancy.** The mouse paper reports 131 inversions larger than 1 kb and cites Supplementary Table 12. ST12 in the released workbook describes centromere coverage. ST19 contains 133 distinct CAST-versus-C57 coordinate rows, all longer than 1 kb. The last two are on chromosomes 17 and 13. The comparison retains every row. [Mouse paper and supplement](https://doi.org/10.1038/s41588-025-02367-z)

## Study data and validation

On grape chromosome 19 the original and packaged callers produced the same 92,543 table records and 92,528 VCF records. On mouse chromosome 19 they produced the same 544,693 table records and 544,426 VCF records. Thirteen mouse records were parent inversions. The length and repeat-coverage filters retained six. Of the four ST19 rows for that chromosome, one had both breakpoints exactly as printed, two partially overlapped retained calls, and one had no overlapping raw inversion call. The mouse results are a comparison against the deposit before manual dotplot review. [Qualification and individual breakpoint comparisons](literature/syri/QUALIFICATION.json)

The grape analysis uses complete chromosome 19 from each of the authors’ WGT2T haplotype FASTAs on Zenodo. The two original gzip archives were verified against the deposit MD5s. The mouse comparison uses chromosome 19 from C57BL/6J assembly GCA_964188535.1 (OZ077260.1) and CAST/EiJ assembly GCA_964188545.1 (OZ077279.1). Input chromosome identifiers were normalized to `chr19` in both comparisons. The mouse repeat annotation comes from the UCSC assembly hub for the same reference. The chosen intervals are the `LINE/L1` family from that repeat track. The study did not provide a mask proving that its review used exactly these model intervals. [Grape paper](https://doi.org/10.1038/s41588-024-01967-5) · [Grape assemblies](https://zenodo.org/records/10846425) · [Mouse assembly and repeat annotation](https://hgdownload.soe.ucsc.edu/hubs/GCA/964/188/535/GCA_964188535.1/)

Restore the generation-pinned references into a new directory and decompress the four chromosome FASTA files. Retain the original archives for checksum verification. Run `python3 tools/literature/syri_study_inputs.py REFERENCE_DIR` to re-extract the grape chromosomes, ST19 table and L1 BED. With the JDK, bedtools and the pinned SyRI environment available, run `python3 tools/literature/validate_syri.py REFERENCE_DIR OMICSMATIC_JAR SYRI_PREFIX` to run the original and packaged pipelines and compare them. The comparison checks every table row, all VCF content except the file date, the upstream summary, and inversion lengths and repeat coverage against bedtools. [Reference restore commands](literature/syri/REFERENCE-GCS.json) · [Qualification results](literature/syri/QUALIFICATION.json)
