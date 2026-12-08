# ExpansionHunter Denovo 0.9.0 original caller

`expansionhunter-denovo original-profile` runs the released Illumina executable on one human short-read BAM or CRAM. It identifies pairs of in-repeat reads (IRRs) and localizes anchored IRRs by the position of their mate. `original-merge` combines individual STR profiles into a cohort profile. P179 used this catalogue-free workflow for discovery. A separate tool, ExpansionHunter, genotypes named loci from a supplied catalogue. [Tagged EHdn source and usage](https://github.com/Illumina/ExpansionHunterDenovo/tree/5a48ed8b6dceb8d772f702e239c5afede9d5108c)

## Run

Install the original v0.9.0 Linux x86-64 release and supply its executable with `--executable`. The default search starts at `$HOME/.local/opt/omicsmatic/expansionhunter-denovo/0.9.0/bin/ExpansionHunterDenovo`, then checks `PATH`. The adapter verifies the release banner. The tag carries the Apache 2.0 license. The recorded SHA-256 identifies the binary used for validation. [Release](https://github.com/Illumina/ExpansionHunterDenovo/releases/tag/v0.9.0) · [Runtime and input provenance](ORIGINAL-RUNTIME.json)

```sh
samtools faidx GRCh38.fa
java -jar omicsmatic.jar expansionhunter-denovo original-profile \
  --reads sampleA.bam --reference GRCh38.fa --out profiles/A
java -jar omicsmatic.jar expansionhunter-denovo original-profile \
  --reads sampleB.cram --reference GRCh38.fa --out profiles/B
printf 'sample_id\tstatus\tpath\nA\tcase\tprofiles/A/original/sample.str_profile.json\nB\tcontrol\tprofiles/B/original/sample.str_profile.json\n' > samples.tsv
java -jar omicsmatic.jar expansionhunter-denovo original-merge \
  --manifest samples.tsv --reference GRCh38.fa --out cohort
```

Use local files. The input reference must match the assembly used for alignment. A FASTA index is required for CRAM and cohort merging. BAM profiling streams the records without a BAM index. An optional manifest header names `sample_id`, `status` and `path`. Paths resolve relative to the manifest directory and may contain spaces. Each sample ID must be unique, contain no whitespace, and have status `case` or `control`.

The single-sample output directory contains `original/sample.str_profile.json` with estimated depth, mean read length, motif counts and anchor regions. `original/sample.locus.tsv` reports locus counts, their 30×-normalized values and estimated heterozygous sizes in repeat units. `original/sample.motif.tsv` reports paired IRRs by motif. The optional `--log-reads true` creates `original/sample.reads.tsv` with individual read names and positions. Keep this file with the individual alignment data. Merging writes `original/cohort.multisample_profile.json`, sample-level totals in `summary.tsv`, and the input mapping in `samples.tsv`.

## Warnings and recovery

- **SKIP3** means that a required local input, compatible binary or FASTA index is unavailable. The printed message identifies the prerequisite. Restore the file, or run `samtools faidx` on the alignment reference, then rerun with a fresh output path.
- **FAIL2** reports an invalid manifest, malformed profile, incompatible reference, empty alignment depth sample, upstream failure, timeout or incomplete product. Check `WARNINGS.md` and `caller.log`, when present. The adapter withholds partial result tables. For a timeout, verify input size and retry with a larger `--timeout-seconds`.
- **Coverage and mates affect the interpretation.** EHdn estimates depth from observed reference contigs at BAM dictionary indices 0 through 22 using their complete lengths. A small alignment slice can therefore have an extremely low depth and extreme normalized counts. Whole-genome paired reads with their mates support genome-wide discovery. A zero channel is a valid measurement.
- **Set motif-length limits during profiling.** The defaults are 2 through 20 bases. The tagged merge command accepts the same options but retains every motif in its input profiles. A valid cohort with zero evidence has JSON `"Counts": null`.
- The defaults for `--min-anchor-mapq` and `--max-irr-mapq` are 50 and 40. Overlapping MAPQ ranges admit additional IRR candidates. The adapter warns about this choice and preserves the original counts.

## Qualification

All 42 single-sample profiles and six merges matched direct calls to the tagged executable byte for byte across 145 scientific files. The 28 tagged example BAMlets reproduced all 86 corresponding deposited profiles, tables and cohort JSON files. Converting one released BAM to CRAM 3.0 preserved its three scientific products. Twenty controls exercised valid encodings, omitted products, version, input and index errors, option checks, upstream errors, and process timeout. [Original comparisons](ORIGINAL-COMPARISON.json) · [Diagnostics](ORIGINAL-DIAGNOSTICS.json)

Six genuine 1000 Genomes Phase 3 individuals contributed 30,136,798 primary reads from their complete producer-distributed chromosome 20 BAMs. The original reference sequence matched the BAM dictionary by length and MD5. With default MAPQ settings, the merged profiles contained 155 paired IRRs across 16 motifs and zero anchored IRRs. Changing the maximum IRR MAPQ to 100 produced 214 pairs and 767 anchored observations across 109 motifs and 140 merged regions. Chromosome 20 files can omit mates elsewhere in the genome. The higher threshold is a sensitivity analysis. Group labels here served only to exercise cohort analysis. The independent recount checked raw support, coordinate assignment, mean read length, depth, normalized counts and the size estimate against the original products. [Recount](ORIGINAL-COUNTS.json) · [Public alignment sources](ORIGINAL-RUNTIME.json)

Source and release archives and the compressed UCSC chromosome 20 reference are recoverable by exact GCS object generation. The private scientific archive contains the six original BAMs, their individual outputs and measured cohort merges. Restore instructions, sizes and checksums are recorded separately. [Reusable references](ORIGINAL-REFERENCES.json) · [Private custody receipt](ORIGINAL-RETENTION.json)
