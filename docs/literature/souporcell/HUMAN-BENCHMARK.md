# Human donor assignment from measured allele counts

The final packaged `souporcell count` produced byte-identical REF and ALT matrices, variant labels and ordered barcodes to VarTrix 1.1.22 on two real human inputs. At each of the two thresholds below, `souporcell assign` reproduced every byte of the original clustering likelihood and Troublet tables on all three cases. The third case uses a prespecified mixture of the measured HipSci profiles. Four additional replicates per execution path with the same seed, worker count and 10/10 settings agreed exactly on each case. Four Troublet repeats on fixed count and clustering files also agreed. [Aggregate verification](HUMAN-BENCHMARK.json)

## Donor agreement and doublet recovery

**Limited coverage matters.** Under the pipeline default, 381 of 384 cells in the bounded blood panel remained unassigned. On the genuine HipSci preparations, only 68 of 128 held-out source barcodes received a singlet call. Of these, 66 matched their known source. The software called none of the 32 constructed heterotypic mixtures a doublet at either threshold. Ten received singlet calls and 22 remained unassigned. An unassigned barcode has no confident donor attribution. [Complete status cross-tabulations](HUMAN-BENCHMARK.json)

| Source and setting | Loci used | Held-out reference singlets | Called singlets within them | Correct donor within those calls | Correct raw winning cluster across held-out singlets | Detected reference doublets |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Demuxlet PBMC, 10/10 | 7 | 185 | 3 | 3 | 74 | 0/15 |
| Demuxlet PBMC, 4/4 | 24 | 185 | 5 | 5 | 67 | 0/15 |
| HipSci measured, 10/10 | 10 | 128 | 68 | 66 | 91 | — |
| HipSci measured, 4/4 | 23 | 128 | 73 | 72 | 99 | — |
| HipSci profile mixtures, 10/10 | 10 | 96 | 36 | 35 | 82 | 0/32 |
| HipSci profile mixtures, 4/4 | 23 | 96 | 39 | 38 | 82 | 0/32 |

10/10 is the published Souporcell pipeline default for minimum cells observing each allele. Invoking the Rust clustering binary directly without these switches uses 4/4. A side-by-side comparison must pass both thresholds explicitly. The numbers above compare exact settings at one worker, 100 restarts and seed 117. Changes in accepted calls with 4/4 and 10/10 arise from admitting different loci. [Original pipeline, lines 14–15](https://github.com/wheaton5/souporcell/blob/12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e/souporcell_pipeline.py#L14-L15) · [Original binary, lines 551–554](https://github.com/wheaton5/souporcell/blob/12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e/souporcell/src/main.rs#L551-L554)

Cluster numbers have no fixed donor identity. For each reference donor, we ordered its known-source or comparator singlets by SHA256 of a fixed prefix and barcode, and used the first half to select the cluster-to-donor permutation maximizing raw-winner agreement. The table evaluates the untouched remainder, with all doublets reserved for evaluation. No reference label or calibration barcode assignment entered the clustering model. Profile mixtures reuse the measured barcodes within their own constructed pool. P008 and P032 supplied the paper-specific use cases, and separate public donors supplied these benchmarks. [Evaluation script](../../../tools/literature/souporcell/human_benchmark.py) · [Paper-specific evidence](STUDIES.md)

## What the inputs establish

- **Demuxlet PBMC** covers the first 50 Mb of chromosome 1 in the authors’ publicly released human blood experiment. The existing panel preserves 600,174 alignments from 384 barcodes selected by hash from the published whitelist, with 5,758 ordered SNPs. The authors’ full-data genotype-informed calls supply a comparison for the same barcodes. They label 368 singlets, 15 doublets and one ambiguous barcode. These calls carry their own inference uncertainty. [Source analysis and original data links](../popscle/REFERENCE-GCS.json) · [Demuxlet study](https://doi.org/10.1038/nbt.4042)
- **HipSci known source** uses separate 10x iPSC preparations from the original Souporcell study. Each preparation had 32 deposited sequencing splits. We used the smallest submitted CRAM file by byte size for each of the two preparations. The source recovery script’s `--verify-lane-selection` option checks that selection against the ENA inventory. Within each lane we selected the 128 most-read exact 16-base barcodes before genotyping, breaking ties lexically. Individually hashed cell identifiers hid preparation identity from the model. Reads with complete barcode and UMI bases contributed 791,149 cDNA reads, of which 677,626 mapped uniquely to GRCh37 with STAR 2.7.3a. VarTrix used the matching chromosome 1 reference, all 18,116 biallelic SNPs from the independent donor panel, MAPQ 30 and UMI counting. Preparation identifies the source donor. It does not establish the physical number of cells contributing to every barcode. This is a bounded reanalysis of original source lanes. [Original Souporcell study](https://doi.org/10.1038/s41592-020-0820-1) · [ENA lane 1](https://www.ebi.ac.uk/ena/browser/view/ERR3863865) · [ENA lane 2](https://www.ebi.ac.uk/ena/browser/view/ERR3863869)
- **HipSci constructed pairs** combine measured profiles after allele counting. A fixed hash ordering within each preparation paired 32 barcodes from one donor with 32 from the other without genotype-based selection. The two columns’ reference and alternate counts were added at every observed locus. The resulting pool contains 192 unmodified source barcodes and 32 known heterotypic pairs. The pairs serve as a measured-profile doublet challenge. They have no physically observed doublet labels and do not reproduce the original paper’s mixing experiment or sensitivity estimate. [Pair construction](../../../tools/literature/souporcell/hipsci_mixture.py)

## Reproduce the comparison

Use the qualified JAR identified in the aggregate verification, matching installed Souporcell release tag 2.5 and VarTrix 1.1.22 binaries, STAR 2.7.3a, samtools, bcftools, Python 3.11+ and authenticated read access to the generation-pinned project references. The Souporcell binaries from tag 2.5 print version 2.4. The replay uses a new private directory, with space for the approximately 29 GB STAR index and additional input and output data. Restore the original panel and index from the existing generation receipts. The two original CRAMs and matching FASTA also have a separate public-source recovery script and cloud receipt. [PBMC reference](../popscle/REFERENCE-GCS.json) · [Genome index](../arriba/UPSTREAM-INDEX-GCS.json) · [Human references](HUMAN-REFERENCES.json) · [Software installation](WORKFLOW.md)

```sh
python3 -B tools/literature/souporcell/human_workflow.py NEW_PRIVATE_DIR \
  --jar /path/to/qualified.jar --star /path/to/STAR \
  --vartrix /path/to/vartrix --souporcell-bin /path/to/souporcell/bin
```

The workflow selects and aligns the independently sequenced reads, checks the VCF REF bases, compares all four ordered count outputs, runs matched donor assignments and writes aggregate diagnostics. Retain the cell-level files privately. On sparse material, inspect the number of retained loci, unassigned counts and held-out donor agreement before interpreting any assignment. A software match alone gives no estimate of biological doublet sensitivity. [Replay program](../../../tools/literature/souporcell/human_workflow.py)
