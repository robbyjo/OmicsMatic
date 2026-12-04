# Calling fusion transcripts with Arriba

`arriba-call` runs the original Arriba caller against STAR alignments from human tumor RNA sequencing. Select the release and matching reference files explicitly. The aligned reads, FASTA, annotation and databases must share a genome build and coordinate convention. [Original input formats](https://github.com/suhrig/arriba/blob/v2.3.0/documentation/input-files.md)

## Arriba 1.2.0 with separate chimeric alignments

The P082 study reported Arriba 1.2.0, two-pass STAR 2.5.3a, GRCh38, and a separate chimeric alignment file. Supply the main alignment and the corresponding chimeric reads from the same sample. [P082 methods](https://doi.org/10.1038/s41588-024-01999-x)

```sh
java -jar omicsmatic.jar arriba-call --version 1.2.0 \
  --bam Aligned.out.bam --chimeric Chimeric.out.sam \
  --assembly GRCh38.fa --gtf genes.gtf --blacklist /refs/blacklist_hg38_GRCh38_2018-11-04.tsv.gz \
  --executable /path/to/arriba_v1.2.0/arriba --out tumor-arriba120
```

Use the actual filenames from your release and reference installation. Version 1.2.0 supports `--fusion-transcript`, `--peptide-sequence` and `--read-identifiers` for its optional evidence fields. The distributed example script uses the first two switches. The study did not specify every caller switch. [1.2.0 example](https://github.com/suhrig/arriba/blob/v1.2.0/run_arriba.sh) · [1.2.0 options](https://github.com/suhrig/arriba/blob/v1.2.0/source/options.cpp)

## Arriba 2.3.0 with embedded chimeric alignments

The P089 study reported Arriba 2.3.0 and STAR 2.7.3a. For STAR alignments generated using `--chimOutType WithinBAM`, the main BAM already contains the supplementary alignments. Select the actual reference files used for your sample. Extended Data Figure 7c attributes the RNA-supported fusions to Arriba and records visual review with IGV. The example supplies the three optional annotation databases in the upstream release workflow. [P089 methods and figure](https://doi.org/10.1038/s41588-023-01561-1) · [2.3.0 example](https://github.com/suhrig/arriba/blob/v2.3.0/run_arriba.sh)

```sh
java -jar omicsmatic.jar arriba-call --version 2.3.0 \
  --bam Aligned.out.bam --assembly GRCh38.fa --gtf genes.gtf \
  --blacklist /refs/blacklist.tsv.gz --known-fusions /refs/known_fusions.tsv.gz \
  --tags /refs/known_fusions.tsv.gz --protein-domains /refs/protein_domains.gff3 \
  --executable /path/to/arriba_v2.3.0/arriba --out tumor-arriba230
```

Both releases accept `--chimeric` for separate chimeric data, `--known-fusions` for a curated fusion list and `--strandedness auto|yes|no|reverse` for the library protocol. Each omitted option retains the original caller default. Version 2.3.0 accepts `--discarded-details` to include additional evidence for filtered calls. Upstream accepts SAM, BAM and CRAM alignments. For CRAM, prepare the matching FASTA index with `samtools faidx`. [2.3.0 options](https://github.com/suhrig/arriba/blob/v2.3.0/source/options.cpp)

## Reports and warnings

- `results/fusions.tsv` contains passing calls. `results/fusions.discarded.tsv` contains filtered candidates. Both retain the original column order and values, including partners, strand, one-based breakpoints, split-read counts on either side, discordant mates, confidence and filters. A successful empty report retains its original header. [Original report fields](https://github.com/suhrig/arriba/blob/v2.3.0/documentation/output-files.md)
- `manifest.yaml` records the requested and detected version, the executable and input checksums, the exact original command arguments and counts of passing and discarded rows. `arriba.log` contains the caller output.
- **A missing or mismatched executable exits 3.** Install the selected upstream release on Linux and supply its executable with `--executable`. OmicsMatic also checks `~/.local/opt/omicsmatic/arriba/VERSION/bin/arriba` and then `PATH`. The release archive includes the supplied databases. [Arriba releases](https://github.com/suhrig/arriba/releases)
- **A calling or validation error exits 2.** Read `WARNINGS.md` and `arriba.log`, correct the reported input or reference problem, and choose a fresh output directory. A completed run can also contain upstream warnings. If you deliberately disable a filter, use `--disable-filters` with its exact original name. A run without a blacklist must explicitly include `blacklist` in that list. Supply the release- and assembly-matched blacklist for standard human tumor calling.

## Exporting Arriba 2.3.0 breakpoints to VCF

For a 2.3.0 passing TSV, the native Java exporter writes two reciprocal VCF 4.3 breakend records per fusion. It looks up each reference allele in the same human assembly used for calling. The original converter assigns QUAL values of 0.5, 2 and 5 to low, medium and high confidence. [Original Arriba exporter](https://github.com/suhrig/arriba/blob/v2.3.0/scripts/convert_fusions_to_vcf.sh)

```sh
java -jar omicsmatic.jar arriba-vcf \
  --input tumor-arriba230/results/fusions.tsv --assembly GRCh38.fa --out tumor-breakends
```

The output is `tumor-breakends/results/fusions.vcf`. The Java command also reads gzip-compressed fusion TSVs. Supply a plain or BGZF-compressed FASTA. Existing `.fai` and BGZF `.gzi` indices are used when present. The exporter can build missing indices in memory without modifying the reference directory. Ordinary gzip FASTA must first be decompressed or recompressed with bgzip. Arriba 1.2.0 has a different TSV schema and is outside this exporter’s scope.
