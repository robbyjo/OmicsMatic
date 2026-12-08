# DELLY 0.7.6 original structural-variant workflows

P042 names DELLY 0.7.6 for tumor and matched-normal whole-genome sequencing. Its four downstream criteria concern tumor and normal alternate reads, site mapping quality and panel-of-normals frequency. Manual review follows. The paper omits the command line. The adapter's `--min-mapq` option sets minimum **read** mapping quality for discovery (`call -q`). The benchmark used 15. The paper's cutoff of 15 applies to the downstream **SV** mapping quality. Disabling small-indel discovery with `-n` was an independent benchmark setting. [P042 Methods](https://doi.org/10.1038/s41586-025-09812-3) · [Tagged short-read source](https://github.com/dellytools/delly/tree/6ef8c8b78d61b9a931586504bcd48d190c5d4e98)

## Run the original release

Install the upstream serial Linux x86-64 executable or a build reporting DELLY v0.7.6, plus BCFtools. The adapter discovers the shared binary under `$HOME/.local/opt/omicsmatic/delly/0.7.6/bin/delly`. Set `--executable` and `--bcftools` to select other installed paths. The runtime record gives fingerprints for the released binary, source and license. [Upstream release](https://github.com/dellytools/delly/releases/tag/v0.7.6) · [Runtime record](ORIGINAL-RUNTIME.json) · [Exact GCS restore commands](ORIGINAL-REFERENCES.json)

A BAM manifest is a tab-separated file headed `sample_id` and `bam`. Paths resolve relative to the manifest. Each BAM needs a coordinate-sorted header, an adjacent index, a single matching sample name, and the same ordered sequence dictionary as the other BAMs. Supply a FASTA and adjacent `.fai` with matching contig lengths. A role file gives one BCF sample ID and either `tumor` or `control` per tab-separated line. The optional header is `sample_id` and `role`. Include additional controls as separate rows. A merge manifest contains one BCF or VCF path per line, with optional header `path`.

```text
omicsmatic delly original-call --reference genome.fa --bams samples.tsv --type DEL --out discovery
omicsmatic delly original-filter --input discovery/original.bcf --filter somatic --samples roles.tsv --type DEL --out somatic
omicsmatic delly original-merge --inputs calls.tsv --type DEL --out merged
omicsmatic delly original-genotype --reference genome.fa --bams panel.tsv --sites merged/original.bcf --type DEL --out genotyped
```

Select each type separately from `DEL`, `DUP`, `INV`, `TRA` and `INS`. The adapter stages an indexed BCF from a plain VCF when necessary. Genotyping requires compatible chromosome names, positions, `INFO/SVTYPE`, `INFO/END` and DELLY breakpoint orientation `INFO/CT`. A missing `INFO/MAPQ` in supplied sites becomes zero in the original output. The original filter supports somatic and germline modes. The version 0.7.6 filter parser takes no reference argument. Run `omicsmatic delly original-filter --help` for filter options.

An emitted result includes `original.bcf`, its CSI, decoded `original.vcf`, `source.log` and `summary.tsv`. Merge produces a sites-only BCF. Genotyping produces sample FORMAT columns. **Read WARNINGS.md before interpreting a zero result.** The original caller can return success without writing a BCF when it finds zero variants. The original filter can emit a valid indexed BCF with zero records. The summary distinguishes the two. A nonfinite library coverage estimate raises a warning. For regional BAMs, inspect the library statistics and the distribution of coverage. Missing executables, files or indexes produce **SKIP3** with a restoration action. Invalid roles, mismatched dictionaries and malformed genotype sites produce **FAIL2**.

**Somatic filtering requires unfiltered discovery or genotyping input.** The historical filter writes `INFO/SOMATIC` and `INFO/RDRATIO`. If either field already has a value on a source record, the adapter reports **FAIL2**, gives the coordinate and field, and stops before invoking the filtering operation. A header declaration alone is allowed. Locate the original unfiltered BCF to rerun the analysis. [Source filter implementation](https://github.com/dellytools/delly/blob/6ef8c8b78d61b9a931586504bcd48d190c5d4e98/src/filter.h)

## Human tumor and matched-normal benchmark

The public HCC1954 tumor and HCC1954BL matched-normal linked-read data were generated with Long Ranger 2.1.0. Five hg19 chr21 windows retained 452,725 tumor and 465,435 normal alignment records. The single-contig BAMs preserve coordinates and read groups and omit reads with interchromosomal mates. This benchmark measures intrachromosomal calling. The positive results are regional candidates from a separate cohort. [10x tumor deletion file](https://cf.10xgenomics.com/samples/genome/2.1.0/HCC1954T_WGS_210/HCC1954T_WGS_210_dels.vcf.gz) · [10x normal deletion file](https://cf.10xgenomics.com/samples/genome/2.1.0/HCC1954N_WGS_210/HCC1954N_WGS_210_dels.vcf.gz) · [Inputs and checksums](ORIGINAL-INPUTS.json)

| Original analysis | Result |
|---|---:|
| Joint discovery with small-indel detection enabled | 35 PASS deletions |
| Tumor-only and normal-only deletion discovery | 15 and 27 sites |
| Merge of the two callsets with PASS and PRECISE required | 36 sites |
| Joint genotyping of the merged sites | 36 sites |
| Original default somatic filter | 0 sites in an emitted BCF |
| Regional somatic sensitivity | 1 site |
| Independent producer deletions genotyped in the matched pair | 5 sites |

The regional filtering sensitivity had minimum size 0, minimum tumor alternate fraction 0.10, maximum control fraction 0.05 and minimum tumor coverage 5. It retained chr21:40,442,699–40,443,097, with 3 alternate junction reads out of 27 tumor reads and 1 out of 21 normal reads. The reported site MAPQ was 60. Lowering the deletion library MAD from 9 to 3 with small indels disabled still gave zero. Across a contiguous 5 Mb, chr21:42,000,001–47,000,000, paired-end-only DEL, DUP and INV each gave zero on 2,304,620 tumor and 2,002,965 normal alignment records. [Source and package comparisons](ORIGINAL-COMPARISON.json) · [5 Mb comparison](ORIGINAL-EXTENDED.json)

The initial packaged run matched the decoded VCF headers, INFO, FORMAT, genotypes and record order across the fifteen profiles, including the six expected no-file outcomes. In a separate test, the package genotyped five external sites in the tumor, matched normal and three independent 1000 Genomes participants. An unindexed VCF supplied to the package and an indexed BCF supplied directly to DELLY gave identical decoded results. Four diagnostics tested a missing executable, missing FASTA index, unknown control ID and invalid breakpoint orientation. A subsequent package was checked against the initial original adapter classes and rerun on six profiles spanning all four operations. [Multi-sample and diagnostic checks](ORIGINAL-CONTROLS.json) · [Six-profile comparison](ORIGINAL-PUBLICATION.json)

The final release repeats eight source comparisons across call, merge, genotype and filter. Its somatic filter preflight was checked on a public 103-record COLO829 tumor callset, a previously filtered HCC1954 candidate and the two individual annotation fields. A sentinel counted attempted filtering and verified that all four annotated inputs were rejected before the original filter could run. An unpopulated header declaration passed the preflight. The unmodified executable still produced the same somatic result on the actual unfiltered discovery input. [Final release and compatibility checks](ORIGINAL-FILTER-PREFLIGHT.json) · [Supplemental private retention](ORIGINAL-FILTER-RETENTION.json)

The private retention record gives the recovery path and checksum for the measured inputs and results. The public GCS references contain the released executable, tagged source and hg19 chr21 reference. [Measured data retention](ORIGINAL-RETENTION.json) · [Reproducible scripts](../../../tools/literature/delly/)
