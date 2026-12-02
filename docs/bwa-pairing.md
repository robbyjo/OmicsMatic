# BWA versions and paired-end alignment

Use `read-align` with an explicit BWA edition for short-read mapping. The supported original releases are `0.7.17-r1188` and `0.7.19-r1273`. Omitting `--bwa-version` selects the existing 0.7.19 default. Select the same edition when building the index and aligning reads.

On a Linux host that permits software installation, the following command builds the original 0.7.17 source in a new private runtime directory. It needs Python 3.12 or newer, GCC, make, ar and zlib development headers. The installer verifies the release archive and executable version and records the compiler and binary hash.

```sh
python3 tools/literature/bwa_pairing/install_linux.py --version 0.7.17-r1188 --environment "$PWD/bwa017" --allow-download --allow-source-build
```

For the alignment step corresponding to the liver caQTL study, supply the applicable reference and paired reads. The study aligned per cell type and donor inside WASP. The commands below run the BWA portion.

```sh
java -jar omicsmatic-0.4.1.jar read-align --method bwa-index --bwa "$PWD/bwa017/bwa" --bwa-version 0.7.17-r1188 --reference reference.fa --out new-index
java -jar omicsmatic-0.4.1.jar read-align --method bwa-mem --bwa "$PWD/bwa017/bwa" --bwa-version 0.7.17-r1188 --index new-index --reads R1.fastq.gz --reads2 R2.fastq.gz --sample donor01 --mark-shorter-split-secondary true --insert-size 250,150 --out new-alignment
```

`--insert-size MEAN[,SD[,MAX[,MIN]]]` sets the forward–reverse insert distribution through BWA-MEM’s `-I` argument. All fields are positive and comma-separated. Omitting the option leaves estimation to BWA. Supplying only a mean uses the original program’s default standard deviation of one tenth of that mean. For `250,150`, BWA reports maximum 850 and minimum 1. These limits apply to BWA’s internal distance calculation. `--mark-shorter-split-secondary true` passes `-M`. The SAM output retains flags, read groups, sequence and qualities. `session.yaml` records the actual arguments sent to BWA. [Author’s tagged command parser](https://github.com/lh3/bwa/blob/9f26bfcc7780753129b60717ecab0ebba6f04b7c/fastmap.c)

**Warnings and required actions**

- Exit 3 means the executable is missing, unavailable or differs from the selected edition. Read `WARNINGS.md`, supply the matching executable, or skip that analysis. Building and downloading each require their own opt-in flags.
- Exit 2 means an input, option, index or alignment check failed. Read the diagnostic and use a new output directory after correction. Rebuild the index with the selected edition if its manifest names a different release.
- Check reference composition before use. Some studies used alternate contigs, decoys or historical builds. Extra ALT annotations, UMI or barcode processing, WASP filtering, variant calling and Juicer contact reconstruction have separate requirements.
- P174 used **BWA-meth** for bisulfite sequencing. Its workflow remains pending. P203 prints `0.7.128` and P248 prints `0.7.17-r1198`. Confirm the original executable before attempting exact historical replication.
- GCC 13.3 emitted 11 warnings building 0.7.17 and nine building 0.7.19. Both builds passed the alignment controls. Review compiler diagnostics when changing compilers or build flags.

The 16 comparisons cover supplied and inferred insert sizes, secondary split reporting, single and paired backtracking and both releases. In each case the packaged CLI matched the direct upstream run on every SAM alignment record and tag. The five index files matched byte-for-byte in each release. Synthetic controls included a split read and pairs with varying template lengths. [Comparison results](literature/bwa-pairing/QUALIFICATION.json) · [Paper-by-paper roles](literature/bwa-pairing/SOURCE-ROLES.json)
