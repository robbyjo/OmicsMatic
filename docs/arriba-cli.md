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

On the complete public MCF7 breast-cancer cell-line library SRR064286, the native exporter and original Arriba 2.3.0 script returned byte-identical VCFs for all 40 passing calls and 80 breakend records. Both exporters also agreed on the two records from the separately reprocessed BCR–ABL1 release example. [Caller-to-VCF comparisons](literature/arriba/VCF-CALLER.json)


## Comparison with the MCF-7 breast cancer benchmark

On all 8,412,431 paired reads from SRR064286, Arriba 1.2.0 reported 39 passing fusions and 2.3.0 reported 40. On the same alignments, the packaged command matched the original caller byte for byte in both passing and discarded files. The discarded tables contained 296,913 predictions for 1.2.0 and 232,657 for 2.3.0. Both releases recovered the three experimentally supported gene pairs used in the independent comparison. BCAS4–BCAS3 has two published splice junctions. ARFGEF2–SULF2 and RPS6KB1–VMP1 each have one. The historical name for VMP1 is TMEM49. [Packaged and original caller comparisons](literature/arriba/UPSTREAM-CONTROLS.json) · [Benchmark study](https://doi.org/10.1186/gb-2011-12-1-r6) · [Independent TopHat-Fusion results](https://ccb.jhu.edu/software/tophat/data/result.html)

**Coordinate matching changes the apparent result.** Neither release put a passing breakpoint at both exact published one-based positions for any of the four junctions. For the two BCAS4–BCAS3 junctions and the RPS6KB1–VMP1 junction, both coordinates moved two bases forward. For ARFGEF2–SULF2 they moved one base forward and one base back on opposite strands. With the two outer ends fixed at the published 50-base flanks, all four passing calls in each release produced the exact published 100-base sequence. Report both the coordinates and the joined sequence when comparing these historical callers. One discarded Arriba 1.2.0 call matched both published coordinates exactly. [Passing and discarded calls](literature/arriba/MCF7-STUDY.json) · [Independent sequence comparison](literature/arriba/MCF7-JUNCTION-PLACEMENTS.json) · [Complete private result recovery](literature/arriba/MCF7-RESULTS-RETENTION.json)

## Findings in the two cataloged studies

**Acute myeloid leukemia.** Arriba 1.2.0 recovered both GRCh38 coordinates and both sequence arms from Supplementary Figure 3c in a passing CK397 call. The caller reported medium confidence, split-read counts of 9 and 2, and 14 discordant mates. Among 54,739,358 input pairs, STAR placed six split templates at the printed junction and five three bases farther along both strands. The two placements yield the same joined sequence. These comparisons establish the reported RNA junction. The paper's explanation of its DNA structure relies on separate evidence. [Original and packaged results](literature/arriba/CK397.json) · [Junction sequence comparison](literature/arriba/CK397-JUNCTION-PLACEMENTS.json) · [Private result recovery](literature/arriba/CK397-RESULTS-RETENTION.json)

**Lymphoma.** Arriba 2.3.0 found three passing SUDHL6 junctions joining PVT1 exon 1 to ZCCHC7 exon 3. Exact split alignments supported these junctions in 235, 103 and 12 templates. In RCK8, nine templates supported a passing CD274 3′ UTR junction 32,369 bases downstream of ZCCHC7 in the antisense orientation. The original caller labeled this end by its nearby genomic features. Searches for the literal gene pair can miss it. Both complete reports from each cell line matched the packaged command byte for byte, and all 206 breakends in the passing-call VCFs matched the original converter. The article's cell-line figure gives transcript features without nucleotide coordinates. Primary-tumour sequencing remains under controlled access. [Cell-line comparison](literature/arriba/P089-RESULTS.md) · [Transcript features](literature/arriba/P089-ENDPOINTS.json)

The two GRCh37 Ensembl 87 indices have generation-pinned recovery commands for each of the 15 files that STAR needs. The GRCh38 CK397 index has its own manifest. [GRCh37 indices](literature/arriba/UPSTREAM-INDEX-GCS.json) · [CK397 GRCh38 index](literature/arriba/CK397-GRCh38-INDEX-GCS.json)
