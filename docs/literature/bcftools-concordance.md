# Compare indexed genotypes with BCFtools 1.9

**Use a private directory.** The inputs, verbose reports, sample identifiers, decisions and file paths can be sensitive. This command runs locally. It submits no task and uploads no data.

The [UK Biobank paper](https://doi.org/10.1038/s41586-025-09272-9) describes genome, exome and array comparisons in [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx). [Table S2, page 7](https://github.com/UKBseq500k-methods/sb-ukb-tables/blob/f1a94561243e550e862b991a7500335074245679/Seven_Bridges_UKB_data_processing_supplementary_tables.pdf#page=7) specifies BCFtools 1.9, SNP collapse, filters `.,PASS`, a sample, verbose reports and the extended GRCh38 reference. The command runs that comparison and then [computes non-reference discordance (NRD)](sevenbridges-nrd.md) in Java. Existing reports can go directly to `seven-bridges-qc nrd`.

## Prepare the files

1. Install [BCFtools 1.9](https://github.com/samtools/bcftools/releases/tag/1.9) with HTSlib 1.9 if permitted. Point `--executable` at the executable or use the [default location](../bcftools-studies.md). If installation is unavailable, skip the run. Keep both version lines from `bcftools --version`.
2. Supply uncompressed reference FASTA and its matching `.fai`. Table S2 names `GRCh38_primary_assembly_plus_ebv_alt_decoy_hla.fasta`. Verify contig names, lengths, allele coding, strand and reference bases. The FASTA option in [stats](https://www.htslib.org/doc/1.9/bcftools.html#stats) supports indel context. It cannot establish that two variant files use the same assembly or alleles.
3. Use sorted, indexed BGZF `.vcf.gz` with one TBI or CSI, or `.bcf` with CSI. Regenerate stale indexes. For converted arrays, review the [sort results](array-sort.md) for target contigs. A lifted file can span several target contigs. Consolidate all intended calls for one sample and target chromosome before comparing. The command does not combine multiple files for the same sample and chromosome.
4. Create UTF-8 `pairs.tsv` with tabs. Use paths relative to this list or absolute paths. The example compares one sample on two target chromosomes.

```tsv
chromosome	first	second	sample
chr1	genome.bcf	array1.vcf.gz	S01
chr2	genome.bcf	array2.vcf.gz	S01
```

Use literal contig names in the reference dictionary. Keep the input order fixed across rows. Match IDs before running. Use one ID per row or `-` for **all** samples when the two ID sets are identical. Column order may differ. For each listed chromosome give the same sample roster, exactly once. Check that the list includes every intended chromosome.

```sh
java -jar omicsmatic.jar bcftools-study --method stats --version 1.9 --inputs pairs.tsv --reference ref.fa --out compared --no-config --no-log
```

Each row runs `stats --collapse snps --apply-filters .,PASS -s SAMPLE --verbose --fasta-ref FASTA -r CONTIG FIRST SECOND`. The explicit contig restriction and roster checks bind each report to its row. Use `--timeout` for a per-process limit in seconds. The default is 21600.

For the main-phase subset check, supply the exact reviewed marker positions. The authors' specific marker subset is unavailable here. Optional `--targets sites.bed` adds `-T` for the upstream position test. Use a plain headerless BED file with three tab-separated columns, zero-based starts and excluded ends. Give one sorted, nonoverlapping block of rows per listed contig. A single marker at VCF position 123 uses start 122 and end 123. Check the alleles separately at multiallelic sites.

Only for the main-phase SNP identity comparison, add `--metrics metrics.tsv` using the [QC format](sevenbridges-nrd.md). Supply all and only eligible samples in the pairs, with NRD left as a dash in the metrics. The example assumes that the reviewed BED and metrics are available.

```sh
java -jar omicsmatic.jar bcftools-study --method stats --version 1.9 --inputs pairs.tsv --reference ref.fa --targets sites.bed --metrics metrics.tsv --out selected --no-config --no-log
```

## Check the results before accepting identity

Read **WARNINGS.md** and **analysis-status.json** first. Compare the number of shared records in `comparisons.tsv` with the intended panel. The rows include input and output hashes. Keep `reports.tsv` next to `reports/`. The manifest records input, index, executable and output hashes plus the actual argument lists. For the Java summaries inspect `chromosomes.tsv`, `samples.tsv` and `concordance.tsv`. With metrics, also check `decisions.tsv` and `summary.tsv`.

- **NO_RESULT** on a chromosome means that no records were shared. Check naming, indexes, marker coverage, filters and coordinates. A pooled value can still reflect other chromosomes.
- **MISSING** or a dash means no informative SNPs for the sample. Do not infer identity from a printed zero. The main-phase check requires an unrounded SNP NRD below 0.02. Equality fails. SNP collapse can compare different ALT alleles at one position.
- **SKIP3** indicates an unavailable prerequisite. Restore the requested file or the exact 1.9 executable and library.
- **FAIL2** indicates invalid inputs, an upstream diagnostic or inconsistent results. Read the reported reason. Check indexes, the sample list, site intervals, permissions and disk space. Correct the cause and choose a fresh output directory. The command withholds partial results for both skipped and failed comparisons.

## Reproduce the controls

[Recorded checks](sevenbridges-nrd/CONCORDANCE.json) compare the official all-sample and selected-sample examples, Java-generated indexes, three artificial chromosomes, a BED subset and one BCF/CSI pair. The [verifier](../../tools/literature/sevenbridges_nrd/concordance.py) compares chromosome counts against directly generated reports and pooled counts against an unsplit run. It checks 2,400 genotype matrix entries, the zero-overlap case and eight adverse cases. Reordering the second file's samples tests ID-based matching. The BED check physically removes other positions for the direct comparison.

Place the four public [1.9 test files](https://github.com/samtools/bcftools/tree/1.9/test) `stats.a.vcf`, `stats.b.vcf`, `stats.chk` and `stats.B.chk` in `source/`. Use Java 17 or later, Python 3.10 or later, bgzip, tabix, samtools and the specified 1.9 runtime. Run from the project root with unused output directories.

```sh
java -jar omicsmatic.jar ukb-array-index --input source/stats.a.vcf --sort vcftools --out arrays/a --no-config --no-log
java -jar omicsmatic.jar ukb-array-index --input source/stats.b.vcf --sort vcftools --out arrays/b --no-config --no-log
python3 tools/literature/sevenbridges_nrd/concordance.py --source source --arrays arrays --jar omicsmatic.jar --bcftools /absolute/path/to/bcftools --out checked
```

These tests use public fixtures and simulated calls. They establish neither the study's sample decisions nor the original hosted parser's exact behavior. No access to Seven Bridges or individual UK Biobank records is required for the tests.
