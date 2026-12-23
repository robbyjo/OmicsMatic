# Sort and index lifted array VCFs

Use `ukb-array-index --sort vcftools` after the [PLINK export](plink-vcf.md) and [CrossMap conversion](array-liftover.md). This native Java command sorts each file, writes BGZF and builds a TBI index. It needs no VCFtools, bgzip or tabix installation.

**Check the assembly before comparing genotypes.** Supply the **mapped** VCFs. Keep rejected rows separate. A coordinate sort leaves genotypes, alleles, sample labels and source contig declarations untouched. Review the lift's `records.tsv` and `mitochondrial.tsv` and reconcile the contig dictionary with the target assembly. Use [BCFtools 1.9](bcftools-concordance.md) to compare reviewed calls on each target contig. See [non-reference discordance](sevenbridges-nrd.md) for the later report step.

## Run the command

Point the command at the directory of plain VCFs produced by the CrossMap profile. Each file must be named `chr1.vcf` through `chr22.vcf`, `chrX.vcf`, `chrY.vcf` or `chrM.vcf`. A subset is allowed. Check that the list matches your intended cohort. Sample names and order must agree.

```sh
java -jar omicsmatic.jar ukb-array-index --input lifted/mapped --sort vcftools --out indexed --no-log --no-config
```

For one file, use a fresh output directory. This example sets a 1 MiB sorting target to exercise merging on disk.

```sh
java -jar omicsmatic.jar ukb-array-index --input lifted/mapped/chr1.vcf --sort vcftools --memory-mb 1 --out one --no-log --no-config
```

* Keep each `.vcf.gz` and its `.vcf.gz.tbi` together. A single input produces `array.vcf.gz`. A directory produces a pair for each source file. The source filename alone cannot tell you which target chromosomes are inside. Query all relevant pairs. No cross-file merge or deduplication occurs.
* `sort.tsv` gives source and output names, record and target contig counts, extra records at tied positions, number of sorted runs spilled to disk and SHA-256 digests for input, sorted text, compressed data and index. A zero run count means the sort fit in one memory chunk.
* `--memory-mb` controls the approximate size of a chunk in MiB (1–2048, default 64). The merge opens at most 16 runs at once. Allow additional heap for wide rows, merge buffers and the index. Use a private disk with space for intermediate runs, one uncompressed sorted file and the output pairs.
* For a single file that is already sorted, omit `--sort` and `--memory-mb` to use the [strict indexer](catalog-20261220/README.md). This retains its original file-order checks.

**SKIP3** means a required file or set of chromosome files is unavailable. Check the path and read permissions. **FAIL2** means an option, input, order, allele span, filesystem operation or index failed validation. Inspect `WARNINGS.md` and the console. Check sample ordering and reference alleles, then retry in a fresh directory. A failure in any file withholds the whole batch. **NO_RESULT** marks a header-only input. Never treat an empty index as evidence of sample agreement.

## Scope and checks

The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) describes coordinate sorting with the chromosomal order option, compression and indexing in [Supplementary Note 3, array preparation](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx). This passage does not give releases. We compared against [VCFtools 0.1.16 vcf-sort](https://github.com/vcftools/vcftools/blob/93ec375c933228a91edf30ee28129d9df19fe646/src/perl/vcf-sort), [GNU version ordering used by coreutils 9.0](https://github.com/coreutils/gnulib/blob/9aca7b67333fd0a90bf56104325ce96199644451/lib/filevercmp.c) and [HTSlib 1.19 tabix](https://www.htslib.org/doc/1.19/tabix.html). The paper's separate Vanguard tabix 0.2.6 mention does not establish the array release.

The comparison uses `LC_ALL=C`, version ordering of CHROM, numeric POS and unsigned whole-line bytes for ties. Exact duplicates survive. In coreutils 9.0, literal chromosome spelling resolves equivalent versions before POS. Later releases can differ on labels such as `chr01` and `chr1`. Input is plain UTF-8 VCF 4.1–4.3 with literal alleles and endpoints in 1–536,870,912. Use ASCII chromosome labels beginning with a letter, digit or underscore. Subsequent characters may also include period, hyphen or tilde. The sorter adds a final LF to an unterminated data row. It preserves CRLF and the order of headers. Indexing rejects an ALT list that includes the REF allele.

[Checked results](array-sort/RESULTS.json) use public [UK Biobank Resource 1955](https://biobank.ndph.ox.ac.uk/ukb/refer.cgi?id=1955) and simulated calls for 11 samples. All 802,119 accepted records from the [earlier reconstruction](array-liftover/RESULTS.json) matched the original sorter's output byte for byte after decompression. Sorting changed 110,322 row positions. Six source files contained multiple target contigs. These were chr1, chr7, chr8, chr17, chr19 and chr22. The reconstruction has no tied positions within a target contig in a source file. Separate tests cover ties and repeated rows.

The upstream readback covered all 25 pairs and compared two indexes per file, one created in Java and one created by HTSlib from the same sorted text. Both agreed with sequential scans on all 50 contig lists, 66 whole-contig queries and 314 interval queries. Interval tests cover first and last bases, internal windows, empty ranges and the final base of a deletion where present. Compression bytes can vary by runtime. No participant genotypes or hosted execution were used. The previous 1,950 rejected markers and 1,116 flagged accepted records still require review.

## Reproduce the comparison

First generate the 25 mapped files with the [array-liftover verifier](array-liftover/verify.py). Replace `lifted/mapped` below with the corresponding path. Use the original Perl script and GNU sort for the [comparison](array-sort/verify.py). Supply the two HTSlib tools to the [index check](array-sort/queries.py). Use new work directories and skip any unavailable external check.

```sh
python docs/literature/array-sort/verify.py --java java --jar omicsmatic.jar --input lifted/mapped --perl perl --vcf-sort vcf-sort --sort sort --work compare
python docs/literature/array-sort/queries.py --input compare/java --bgzip bgzip --tabix tabix --work queries
```

The first check verifies original mapped record digests, exact sorted rows, headers and pair membership. The second checks indexes using the VCF files and simulated calls from that first check. For other VCFtools operations see the [population statistics manual](../vcftools.md).
