# BWA-meth alignment of human methylation reads

BWA-meth maps reads from directional bisulfite and enzymatic methylation libraries. The P174 study used it to map paired peripheral-blood reads to GRCh38. The authors’ prepublication environment specifies BWA-meth 0.2.2, BWA 0.7.17 and SAMtools 1.11. [Paper](https://doi.org/10.1016/j.ajhg.2025.12.004) · [Analysis environment](https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/blob/bf4280b304215de76843e9d646c92d1e1fa6d106/envs/nf.yaml) · [Versioned aligner](https://github.com/brentp/bwa-meth/tree/eb91baf0ebccf7a5b1ef17b6aae3c560a5776829)

**Reference names can change in the original 0.2.2 SAM.** An ID starting with lowercase `f` or `r` can lose those characters in mapped records. A colon inside an ID is truncated in the SAM header. In a test with 512 human GM12878 reads and two contigs, all 388 mapped reads were assigned to an all-N decoy after the original software dropped the leading `r` from the true contig name. The packaged original commands reject these names. Rename them consistently in the unconverted FASTA and annotations, keep an old-to-new crosswalk, and rebuild the index. [Measured reference-name controls](ORIGINAL-CONTIG-NAMES.json)

**Recover unmapped, reverse-flagged reads from the original FASTQs.** In the verified historical build, an unmapped record with SAM flags 0x4 and 0x10 retains its original sequence while the quality string follows reverse orientation. This affected 277 of 50,000 primary records in a human GM12878 paired-read comparison. The input FASTQ supplies the correctly paired sequence and quality by read name and mate. The adapter preserves the upstream output, counts the affected records and issues a warning. [Alignment comparison](ORIGINAL.md)

| Command | Inputs and outputs |
|---|---|
| `bwa-meth index` | Copies an unconverted reference FASTA, runs BWA-meth 0.2.2 and BWA indexing, and records the contig dictionary and file checksums. |
| `bwa-meth align` | Takes the resulting index directory and one or two FASTQs. Writes SAM with original read sequences and BWA-meth strand tags. Add `--sort-bam true` for coordinate-sorted BAM. |
| `bwa-meth prepare-reference` | Converts the unmodified FASTA in Java. Writes `reference.fa.bwameth.c2t` for inspection or subsequent upstream indexing. |
| `bwa-meth convert-reads` | Converts FASTQs in Java and writes the interleaved alignment input, including the original sequence and conversion tags for each read. |

```sh
java -jar omicsmatic.jar bwa-meth index --reference GRCh38.fa --out hg38-index
java -jar omicsmatic.jar bwa-meth align --index hg38-index \
    --read1 donor_R1.fastq.gz --read2 donor_R2.fastq.gz \
    --threads 8 --sort-bam true --out donor-alignment
```

For original indexing or alignment, configure the versioned runtime on a Linux host. Select a particular installation with `--bwameth /path/to/bwameth.py`. Make BWA and SAMtools available in that installation’s bin directory or on `PATH`. The Java conversions can run on Windows. Every operation requires a new output directory. [Original runtime and comparison](ORIGINAL.md) · [Native conversion details](NATIVE.md)

**Warnings and recovery.** A missing file, compatible installation or reference index produces exit code 3. Restore the prerequisite named in `WARNINGS.md` and rerun. Invalid inputs, an interrupted or inconsistent alignment, or a failed subprocess produce exit code 2. Check the diagnostic and runtime log before rerunning. Keep the original read pairing, reference build and experiment’s library orientation with each result. The optional coordinate sort retains all alignment records. [Historical workflow and data limits](PAPERS.md)
