# VEST4 transcript-specific annotation

`vest4 annotate` retrieves precomputed human VEST4 scores by forward genomic allele and retains the transcript that each score describes. The primary dbNSFP 4.7a coordinates use GRCh38 and GENCODE 29 / Ensembl 94. The academic release includes VEST4 for noncommercial use. Commercial users should contact Johns Hopkins Technology Transfer about VEST4. [Original dbNSFP releases](https://sites.google.com/site/jpopgen/dbNSFP) · [dbNSFP data terms](https://www.dbnsfp.org/license/) · [dbNSFP v4 methods](https://doi.org/10.1186/s13073-020-00803-9)

## Match an allele or transcript

Supply a VCF or a tab-separated table with `chrom`, `pos` (one-based), `ref`, `alt`, and optional `id`. Each alternate gets its own output record. The query TSV can also specify `transcript`, `protein`, `aaref`, `aapos`, or `aaalt`. Supplied selectors must match the same transcript slot, including accession versions. A blank or dot leaves that selector unrestricted. Where releases use different identifiers, obtain the release mapping and check the protein change before rerunning. [Ensembl discussion of transcript matches](https://sep2025.archive.ensembl.org/info/docs/tools/vep/script/vep_plugins.html#dbnsfp)

```sh
omicsmatic vest4 annotate --input variants.tsv --build GRCh38 \
  --dbnsfp 'dbNSFP4.7a_variant.chr{chrom}.gz' --out transcript-matches

omicsmatic vest4 annotate --input variants.vcf.gz --build GRCh38 \
  --dbnsfp dbNSFP4.7a-hg38.tsv.gz --aggregate max --out maximum-scores

omicsmatic vest4 annotate --input selected-transcripts.hg19.tsv --build GRCh37 \
  --dbnsfp dbNSFP4.7a_variant.chr11.gz --reference hg19.fa.gz --out secondary-positions
```

GRCh38 uses the primary chromosome and position. A matching Tabix index beside a BGZF table enables targeted lookup. Plain or gzipped tables can be scanned without an index. For GRCh37, the program scans the supplied table using `hg19_chr` and `hg19_pos(1-based)` or `hg19_pos` and checks query REF against the assembly-matched FASTA. The command compares the forward alleles as supplied. Reference conflicts require source and allele review. Supply the FASTA `.fai` and, for BGZF FASTA, its `.gzi`.

## Reading the outputs

**transcripts.tsv** lists each matched source record and vector slot, the original Ensembl transcript and protein, amino-acid consequence, VEP protein notation where present, and raw `VEST4_score`. The semicolon-separated scores align positionally with `Ensembl_transcriptid`. Missing slots are retained. `dbNSFP_variant_rankscore` is the source-record, variant-level rank based on its highest score. It may repeat beside different transcript scores. [dbNSFP field definitions](https://grr.seqpipe.org/hg38/scores/dbNSFP4.9a/index.html)

**annotations.tsv** summarizes every query alternate, including unmatched alleles. It records selectors, source-record and slot counts, distinct finite effects, and ranks. The default `--aggregate none` reports `NA` for the aggregate. Select `max` or `mean` to combine the finite identified transcript effects matching the query. An identical transcript/protein/amino-acid consequence contributes once when duplicated in the source. The detailed table preserves each occurrence.

**Warnings and recovery.** Inspect `WARNINGS.md` and the per-query statuses. `profile_absent` means that the genomic allele was present but no slot met the selectors. `no_attributed_score` means the selected slots lacked an attributable finite score. Uncovered positions, unsupported or identical alleles, absent alternates and reference mismatches have distinct statuses. Missing inputs or required indexes produce exit 3 with restoration guidance. Inconsistent vectors, contradictory scores for the same effect or invalid options produce exit 2. Use a new output directory after correcting the input. The separate `vest4 evidence` command applies published computational evidence thresholds.

## Published transcript checks

We compared the packaged command with 363 alleles in the March 2024 academic dbNSFP 4.7a release. Across 901 original transcript slots it retained all 773 finite values and all 128 missing scores. Explicit maximum aggregation reproduced the direct calculations exactly. The largest difference for an explicitly requested mean was 5.56 × 10⁻¹⁷. If a tabix index uses the hg19 coordinate columns or a zero-based convention, the command reports the mismatch and reads the primary columns directly. Reindexing with `tabix -s 1 -b 2 -e 2` on sorted BGZF data enables fast indexed lookups with the original dbNSFP schema. [Numerical comparison](ANNOTATION-COMPARISON.json) · [Archived source and restoration](ANNOTATION-REFERENCES.json)

For P174, specifying each published Ensembl transcript, protein and amino-acid change reproduced all 11 KDM2A scores on both assemblies. Those alleles had 37 available transcript slots. Choosing an allele maximum reproduced none of the 11 printed scores. The raw score and the variant-level rankscore gave the same broad direction for all 11, but six calibrated evidence strengths differed. [P174 comparison](STUDY-P174.json)

P103 reported dbNSFP 4.7. Its released workbook assigns more than one score to 127 alleles. We examined all 26 such alleles on chromosomes 11 and 19 using the full 4.7a chromosome records. All 53 distinct reported values occurred in the 111 matching transcript slots. Only 26 were allele maxima. An exact transcript identifier is required to attribute a particular score to a transcript when several slots share its value. [P103 comparison](ANNOTATION-P103.json)
