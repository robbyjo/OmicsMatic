# Original ExpansionHunter 5.0.0

Run one sample against the reference assembly used to align its reads. Use the release executable from the Linux distribution or set `--executable` to its full path. The installed user-local location is `$HOME/.local/opt/omicsmatic/expansionhunter/5.0.0/bin/ExpansionHunter`. The v5.0.0 tag includes the Apache 2.0 license. Its commit is `9f5db1d4ab72016b2d93330b9792842d71582622`. [Original release](https://github.com/Illumina/ExpansionHunter/releases/tag/v5.0.0) · [Tagged license](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/LICENSE.txt)

```sh
java -jar omicsmatic.jar expansionhunter original-genotype \
  --reads SAMPLE.bam --reference GRCh38.fa --catalog loci.json \
  --analysis-mode seeking --sex male --threads 2 --out sample-eh5
```

`--reads` accepts a single BAM or CRAM. Prepare the reference's adjacent `.fai` using `samtools faidx`. Seeking uses an index on coordinate-sorted reads. The release appends the index suffix to the full path, for example `SAMPLE.bam.bai` or `SAMPLE.cram.crai`. Streaming processes the alignment in one pass and accepts unsorted or unindexed input. Choose the sample-specific sex setting when evaluating sex chromosomes. The upstream default is female. The original catalog uses zero-based, half-open reference intervals. Maintain any graph interruptions, off-target records and variant identifiers when copying a catalog. The caller itself can resolve a chromosome name with or without a leading `chr`. [Tagged usage](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/03_Usage.md) · [Catalog specification](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/04_VariantCatalogFiles.md)

The command retains the original `genotypes.json`, `genotypes.vcf` and graph-realigned `genotypes_realigned.bam` under `original/`. Each `summary.tsv` row carries the original locus, variant type, interval, ploidy, depth, genotype, repeat confidence interval and VCF filter. A compound locus can contribute multiple rows. Repeat genotypes in JSON count repeat units. VCF GT instead indexes the alleles in that individual VCF record. The released caller has no phasing switch. Allele separators and upstream subtype-specific fields are preserved in the raw outputs. The graph BAM belongs to this catalog's graph and is used for graph evidence inspection. [Tagged output specification](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/05_OutputJsonFiles.md)

**Warnings and recovery.** A missing runtime or index produces exit 3 and a recovery instruction in `WARNINGS.md`. A malformed catalog, assembly mismatch, rejected option, nonzero caller exit or timeout produces exit 2. Correct the reported input or configuration and retry in a new output directory. A completed run can still contain `LowDepth` or a missing genotype. Review the original FORMAT fields, the depth and the confidence interval before interpreting that variant. In the all-empty alignment control, all 13 variants were uncalled. Specifying female for the known male HG002 changed the ploidy at AR. Sex and alignment-mode controls are recorded in the comparison receipt.

## Human measurement and independent verification

The independent sample was NIST HG002, with the GIAB Illumina 2×250 assay. The input contains 25,150 public alignment records overlapping six 16 kb windows around AR, CACNA1A, CSTB, DMPK, GIPC1 and HTT. Each target and both flanks are on complete primary chromosomes from the GIAB alignment reference. We used the original NCBI no-alt plus hs38d1 reference and checked all four chromosome MD5s against an independent assembly dictionary. Generic UCSC chromosome downloads differed at three of these whole-chromosome checks and were discarded as reference candidates. The regional input restricts the available pool of distant reads and their mates. This profile contains seven repeats, including the two adjacent HTT repeats, and six independently selected small variants from GIAB v4.2.1. The smaller derived CRAM embeds its regional reference during encoding because the original BAM header names many unrepresented chromosomes. [GIAB alignment and reference provenance](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/novoalign_bams/README_update_feb2019) · [Small-variant benchmark](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/) · [Tandem-repeat benchmark](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/TandemRepeats_v1.0/GRCh38/)

All six small-variant genotypes matched the independent GIAB benchmark. At CACNA1A, CSTB, DMPK and GIPC1, all eight repeat allele lengths matched counts from independently reconstructed phased GIAB v1.0.1 haplotypes in complete Tier 1 regions. AR lacked complete Tier 1 coverage and the compound HTT graph extended beyond a single Tier 1 interval. Those two loci remain execution checks. The high-confidence SNP selection used the closest available genotype-class representative near each autosomal locus, with at least 175 bp separation from repeat boundaries. It measures concordance on deliberately selected positives.

Seven direct versus packaged profiles cover the source example, HG002 seeking and streaming, CRAM, path-aligner with a 750 bp extension, the default-sex sensitivity and zero coverage. Comparisons include every JSON value, every original VCF header and data field, and every SAM field and record multiplicity from each graph BAM. Separate JSON and VCF reviews also reproduced the six human small-variant read counts and genotypes. Native genotyping reproduced all 12 allele-presence statuses and all 12 likelihood ratios at the original six-significant-digit precision. Separate left and right breakpoint counts are unavailable in this source report, so the native breakpoint filter remains unassessed.

**Missing mates in the regional assay.** The original HG002 seeking, CRAM and default-sex runs each logged 10 unavailable mate occurrences. The path-aligner profile with a shorter extension logged nine. The streaming run emitted zero such warnings. Each affected run reports aggregate counts in the console and `WARNINGS.md`. Read identifiers remain in the local caller log. Use the full alignment to assess distant-mate evidence. An equal genotype between these regional modes does not establish how much evidence a full-genome analysis would collect.

The tagged software demonstration contains one small variant and one repeat. Both saved example genotypes were recovered. Its shipped repeat evidence table has spanning-read counts of 38 and 29 for the two alleles. The actual v5 binary reports 47 and 35 on the bundled reads, with additional differences in flanking-read counts. The v5 JSON also includes fragment length. Packaged comparisons use fresh output from the pinned executable and retain the archived fixture discrepancy. P179's ZFHX3 catalog and study-level analysis are documented separately in the study guide.

## Reproduce the checks

The scripts use Linux, Python 3.11 or later, samtools, tabix, Java and the project JAR. Choose a fresh directory on a permitted results host. Run these from the repository checkout. Downloading the exact aligner reference requires about 875 MB of compressed data. The BAM and truth-VCF retrieval uses indexed regional requests.

```sh
scripts=tools/literature/expansionhunter
python3 "$scripts/original_setup.py" "$stage"
python3 "$scripts/original_compare.py" "$stage"
python3 "$scripts/original_compare.py" "$stage" --jar "$jar"
python3 "$scripts/original_small.py" "$stage" "$jar"
python3 "$scripts/original_diagnostics.py" "$stage" "$jar"
```

The reference receipt provides one exact-generation restore command per reusable object. Concatenate the four restored chromosome FASTAs in chromosome 4, 19, 21 and X order and run `samtools faidx` to recover the analysis reference. The private archive retains per-sample alignments, genotypes, benchmark extracts and numeric tables together with its member checksums on the authorized host.

[Runtime and source](ORIGINAL-RUNTIME.json) · [Matched runs and truth comparisons](ORIGINAL-COMPARISON.json) · [Native replay](ORIGINAL-NATIVE-SMALL.json) · [Failure controls](ORIGINAL-DIAGNOSTICS.json) · [Versioned reference recovery](ORIGINAL-REFERENCES.json) · [Private scientific retention](ORIGINAL-RETENTION.json)
