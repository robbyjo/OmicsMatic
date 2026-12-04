# Strobealign for human short-read alignment

`strobealign` maps FASTQ reads to a FASTA reference with the original 0.11.0 or 0.13.0 executable. It writes the original SAM file and calculates flag counts in Java. Choose the general alignment profile or one of the two Locityper profiles below. [Original mapper](https://github.com/ksahlin/strobealign) · [Study roles](literature/strobealign-studies/SOURCE-ROLES.json)

```sh
java -jar omicsmatic-0.4.1.jar strobealign \
  --edition 0.13.0 --executable /path/to/0.13.0/bin/strobealign \
  --profile locityper-target --reference haplotypes.fa.gz \
  --reads1 recruited.fq.gz --interleaved true --mean-read-length 150 \
  --threads 4 --out sample-target
```

| Profile | Reference and input | Alignment behavior |
| --- | --- | --- |
| `standard` | Reference FASTA and one single-end file, two mate files, or one interleaved file | Uses the selected Strobealign edition’s ordinary SAM alignment defaults. The mapper estimates read length unless `--mean-read-length` is supplied. |
| `locityper-background` | Genome FASTA and reads already recruited to the background region | Uses extended CIGAR, requests unmapped-read suppression with -U and retains zero secondary alignments. Version 0.11.0 also disables rescue. Paired reads undergo paired-end mapping. |
| `locityper-target` | Locus haplotype FASTA and reads already recruited to that locus | Maps each end independently. Uses extended CIGAR, k=15 and the original version-specific search for secondary hits. The number of FASTA sequences determines the candidate limit. |

Use `--reads1 R1.fq.gz --reads2 R2.fq.gz` for separate mates, or `--reads1 interleaved.fq.gz --interleaved true` for a single paired stream. An unmarked single file is treated as single-end. All study-profile runs require the rounded mean read length used by Locityper during preprocessing. Pass the actual value for your sample. Input compression is detected from the file contents. This also accepts plain FASTQ emitted by Locityper recruit under a gzip filename. Read recruitment, sample background estimation, downstream likelihood filtering and genotype calls are available through the separate Locityper workflow where documented. [Locityper commands](locityper.md)

The mucin study used Locityper 0.10.9 with Strobealign 0.11.0. The target mode tries and retains up to `min(30000, 30 × haplotypes)` alternatives. The later benchmark used Locityper 0.18.0 with Strobealign 0.13.0. Its limit is `min(25000, 4 × haplotypes)`, and its rescue parameter is `floor(4 × haplotypes / 100) + 1`, bounded between 3 and 25,000. Both profiles use the mapper’s reported alignments. The later likelihood filters use read length and edit distance inside Locityper. [Mucin study](https://doi.org/10.1016/j.ajhg.2024.06.007) · [Complex-locus study](https://doi.org/10.1038/s41588-025-02362-4) · [Historical target mapping source](https://github.com/tprodanov/locityper/blob/62085def7ea9016a806b9e24265e52433cf5fad9/src/command/genotype.rs) · [0.18.0 target mapping source](https://github.com/tprodanov/locityper/blob/v0.18.0/src/command/genotype.rs)

## Runtime and output

The two verified Linux x86-64 installations reside in the corresponding Locityper prefixes on the authorized Linux host. Supply `$HOME/.local/opt/omicsmatic/locityper/0.10.9/bin/strobealign` for 0.11.0 and `$HOME/.local/opt/omicsmatic/locityper/0.18.0/bin/strobealign` for 0.13.0. An existing standalone executable of the same edition also works. The Locityper installation guide and explicit dependency locks provide recovery instructions. [Installation guide](locityper.md) · [0.11.0 dependency lock](../tools/literature/locityper/legacy-deps.explicit) · [0.13.0 dependency lock](../tools/literature/locityper/linux-64.explicit)

**Warnings and required actions**

- A missing executable or a version mismatch skips the analysis with exit code 3. Install the requested release and set `--executable`. See `WARNINGS.md` for the exact reason.
- Malformed mate inputs, an invalid reference, a mapper error or a timeout returns exit code 2. Inspect the diagnostic and `mapper.stderr.log`, correct the inputs or time limit, and rerun into a new directory. Failed and skipped attempts publish no SAM results.
- If no primary reads map, check the sample, reference and profile before interpreting the zero count. Background mode omits unaligned single-end records. In both paired comparisons the original mapper retained seven unmapped mates alongside their mapped partners. The manifest records how many input read ends were examined.
- A successful run contains `results/alignments.sam`, `results/flagstat.json`, the original mapper log and a manifest with input and runtime hashes. Large repetitive haplotype panels can produce many secondary alignments. Allow enough disk space for the complete SAM. The default timeout is 3,600 seconds.

## Independent comparisons

Both releases were tested on public HG00096 reads from the MUC5AC and MUC5B intervals. The mucin paper lists HG00096 in Supplementary Table S2, row 10. The input used complete mate pairs from the public 1000 Genomes CRAM, recruited with the released Locityper 0.18.0 tool to the deposited 86- and 82-sequence panels. Background tests used a reproducible subset of HG00096 reads from the published chromosome 17 interval and mapped them against chromosome 17. General alignment tests used paired chromosome 11 reads and single chromosome 19 reads. The verifier compares all SAM records with separate original-program runs and checks Java flag counts against SAMtools. It excludes the invocation string in the program header because the packaged and direct commands have different paths. [Numerical results](literature/strobealign-studies/QUALIFICATION.json) · [Public reference generations](literature/strobealign-studies/REFERENCE-GCS.json)

The 2024 mucin paper constructed a different 198-haplotype panel on CHM13. These technical comparisons do not reproduce that original panel, its cohort genotypes, or the entire whole-genome benchmark. The native flag summary counts alignments and primary read ends. Secondary hits can make alignment totals much larger than the input read count.

### Reproduce

Restore each object from the reference manifest using `gcloud storage cp 'URI#GENERATION' FILENAME` into an empty working directory. Copy the manifest there as `REFERENCE-GCS.json`, and build the executable JAR. Run the following from the restored directory. Each stage uses the preceding stage’s files. `prepare` checks every input digest. [Verification script](../tools/literature/strobealign_qualify.py)

```sh
export VERIFY=/path/to/OmicsMatic/tools/literature/strobealign_qualify.py
export LEGACY=/path/to/locityper/0.10.9/bin MODERN=/path/to/locityper/0.18.0/bin
export JAR=/path/to/OmicsMatic/build/cli/omicsmatic-0.4.1.jar
python3 "$VERIFY" prepare --legacy-bin "$LEGACY" --modern-bin "$MODERN"
python3 "$VERIFY" direct --legacy-bin "$LEGACY" --modern-bin "$MODERN"
python3 "$VERIFY" compare --legacy-bin "$LEGACY" --modern-bin "$MODERN" --jar "$JAR"
```
