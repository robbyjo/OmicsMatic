# P124 and Bowtie 1.0.0

The ATAC-seq methods in P124 specify 50-base paired-end sequencing, adapter trimming, alignment to human hg38 with Bowtie 1.0.0, then exclusion of blacklisted regions and duplicates. The original alignment flags were `-v 2 --best --strata -m 1`. A different paragraph explicitly credits Bowtie 2 for aligning guide-counting reads. The version number follows a citation marker in the ATAC paragraph, which obscured the original Bowtie attribution in the earlier catalog. [Paper](https://doi.org/10.1038/s41588-023-01554-0) · [Version and paragraph audit](SOURCE-ROLES.json)

To run the historical alignment on your own paired FASTQs, supply a prefix built with the same version and the correct hg38 reference.

```sh
java -jar omicsmatic.jar bowtie1 build-original --version 1.0.0 --bin-dir /path/to/bowtie-1.0.0 \
  --reference hg38.fa --out hg38-build
java -jar omicsmatic.jar bowtie1 align-original --version 1.0.0 --bin-dir /path/to/bowtie-1.0.0 \
  --index hg38-build/index --reads R1.fastq.gz --mates R2.fastq.gz \
  --mismatches 2 --best --strata --suppress-over 1 --unaligned --suppressed --out atac-align
```

The two side-output options preserve the reason for exclusion. Omitting the suppressed file can cause the source to include over-limit reads in its unaligned file. Bowtie 1.0.0 reports the number of aligned templates differently from 1.3.1. The adapter retains its original log, writes a common count table and verifies it against the SAM records and each requested side file. Keep the historical SAM flags and its unmapped records. If you request an option unavailable in 1.0.0, the adapter explains which setting to remove. [Original commands and setup](ORIGINAL.md)

## Historical release verification

The test used public hg38 chromosome 22 and **1,149 pairs of synthetic 50-base reads** derived from that reference. It exercises both orientations, templates with zero to three introduced mismatches, repeated chromosome segments and a pair with no valid placement. Of the 1,149 pairs, 865 were reported, 54 exceeded the best-stratum hit limit and 230 were unaligned. The two execution paths agreed on all six index components, all three inspection products, 2,298 ordered SAM records and both mates in each of the two exclusion FASTQs. This tests the alignment settings on a single chromosome. The paper's participant libraries, genome-wide peak calls and downstream interventions were outside this comparison. [Scientific results](HISTORICAL-COMPARISON.json) · [Public references and restore commands](HISTORICAL-REFERENCES.json)

The historical Linux binaries were built from unmodified upstream source at commit `85fad1d77775e773611c3d16f3d1fb527c32f4b7`, using GNU make, g++ and `EXTRA_CXXFLAGS=-std=gnu++98`. All three executables reported version 1.0.0. For the numerical comparison run `qualify_historical.py` with the pinned public chromosome FASTA, directly built index prefix, original binary directory, OmicsMatic JAR and a fresh output directory. The verifier builds a second index through the packaged command. [Historical release](https://github.com/BenLangmead/bowtie/tree/85fad1d77775e773611c3d16f3d1fb527c32f4b7) · [Verification script](../../../tools/literature/bowtie1/qualify_historical.py)
