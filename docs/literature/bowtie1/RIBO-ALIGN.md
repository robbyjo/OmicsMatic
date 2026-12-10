# Two-pass alignment for ribosome profiling

Lee et al. used Bowtie 1.3.1 to remove ribosomal RNA and identify footprints mapping to the forward strand of one best-scoring transcript. Their released FASTA contains the selected coding transcript for each of 20,145 *C. elegans* genes, with flanking sequence. Reference order can affect alignment tie-breaking. Use the original FASTA when available. [Paper](https://doi.org/10.1038/s41586-025-10058-2) · [Author archive](https://doi.org/10.5281/zenodo.17886707)

Supply single-end four-line Phred+33 FASTQ after Cutadapt and 5′ trimming. Record the trimming parameters and any length filter alongside the input.

```sh
java -jar omicsmatic.jar bowtie1 build-original --reference rrna.fa --out rrna-build
java -jar omicsmatic.jar bowtie1 build-original --reference C_elegans.WBcel235_21bpREALutr.fa --out tx-build
java -jar omicsmatic.jar bowtie1 ribo-align --reads trimmed.fastq.gz \
  --rrna-index rrna-build/index --transcript-index tx-build/index \
  --rrna-mismatches 2 --threads 4 --bam --out worm-library
```

The first pass searches both orientations and reports one qualifying rRNA alignment per template. The example allows two mismatches. The paper leaves the rRNA reference and mismatch setting unspecified. Supply the value used for your library. The second pass consumes the first pass's unaligned FASTQ and applies `-y -a -m 1 -v 2 --norc --best --strata`. An exact hit can survive a poorer match elsewhere. Equally good hits at multiple positions suppress the template. [Bowtie 1.3.1 manual](https://github.com/BenLangmead/bowtie/blob/v1.3.1/MANUAL.markdown)

## Reading the output

- In `read-accounting.tsv`, input reads equal rRNA-aligned reads plus reads entering the transcript search. The latter equal unique best-stratum hits, multiple best-stratum hits and reads with no qualifying transcript placement.
- `footprint-lengths.tsv` counts unique forward alignments by length. Read names and coordinates can repeat. Every qualifying record counts.
- `rrna/` and `transcript/` contain the original stage outputs, hashes and run settings. The second stage retains unaligned and suppressed reads in separate FASTQs.
- `--bam` writes `transcriptome.bam` for riboWaltz. Supply a sample manifest and an annotation with matching transcript IDs and CDS bounds to continue. [riboWaltz input format](../ribowaltz/README.md)

## Warnings and required actions

- **SKIP3** indicates an unavailable input, index or original 1.3.1 runtime. Supply the complete index basename and matching executables, then choose a fresh output directory. [Runtime setup](ORIGINAL.md)
- **FAIL2** identifies malformed FASTQ, unsupported parameters, upstream errors, or a discrepancy between the aligner and its output files. Check the indicated stage and input. A failed second pass publishes no partial result.
- Complete rRNA depletion yields zero transcript counts and a header-only alignment. Check library composition and the rRNA reference. When no unique transcript hits remain, inspect the suppressed and unaligned counts before interpretation.
- If the historical aligner rejects very short reads, apply and record a justified preprocessing rule. The command has no implicit length filter. The earlier riboWaltz reconstruction used an explicit 15-nt minimum as a sensitivity setting. [Earlier reconstruction](../ribowaltz/PAPERS.md)

The source comparison exercises all-rRNA, zero-input and no-unique-hit libraries, tied placements, an exact hit with a poorer alternative, reverse-only sequence and repeated read names. It checks every scientific SAM field and optional tag, each side FASTQ and the compressed BAM handoff. [End-to-end verifier](../../../tools/literature/bowtie1/qualify_pipeline.py)
