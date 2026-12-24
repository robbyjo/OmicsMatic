# Merge coordinate-sorted alignment files with SAMtools

Use `hts-tools --method sam-merge` to combine sequencing lanes, replicates or per-cell alignment files into a single BAM. For a Java-only merge, including optional filters and a BAI, follow the [native pooling guide](literature/sam-native-merge.md). The default command runs SAMtools 1.24 with HTSlib 1.24. It checks coordinate order, reference lengths, alignment records and the read-group and program metadata associated with each record.

Create a UTF-8 text file with one local SAM or BAM path per line. Relative paths start at the directory containing the list. Spaces in filenames are literal. Each entry contributes its reads, so listing a file twice includes its reads twice. The following list pools two lanes of one donor.

```text
donor-A/lane-1.bam
donor-A/lane-2.bam
```

```sh
java -jar omicsmatic-0.4.1.jar hts-tools --method sam-merge --input donor-A.txt --out donor-A-merged --threads 2 --seed 1
```

The command searches `PATH` for SAMtools. Supply `--samtools /path/to/samtools` to choose a private installation. On Windows x86-64, the project installer supports `python tools/literature/install_hts_dependencies.py --allow-download` and writes the pinned executable to `build/omics-hts/ucrt64/bin/samtools.exe`. Set `--threads` to the number of additional compression threads. An optional nonnegative integer `--seed` makes generated header ID suffixes reproducible.

**Check grouping before pooling.** P073 combined alignments within a donor and cell type. P187 combined donors within a cell type after handling duplicate reads within nuclei. P138 retained individual biological replicates for separate peak calls as well as merging them. SAMtools uses the list you supply. Every input must have a compatible reference and be in coordinate order. When input headers reuse a read-group or program ID, SAMtools can give it a new suffix and update the associated reads. [SAMtools 1.24 merge manual](https://www.htslib.org/doc/1.24/samtools-merge.html) · [Paper-specific methods](literature/samtools-merge/SOURCE-ROLES.json)

| Outcome | Files and action |
| --- | --- |
| Completed | Use `alignment.bam`. Check the input file and record counts in `results.tsv`, and the source file hashes and commands in `session.yaml`. Merging does not remove duplicate reads. |
| Completed with warnings | Read `WARNINGS.md` and `merge.log`. SAMtools drops a read’s `RG` or `PG` tag when its source header omits the referenced ID. The metrics count these tags. Recover the original headers before relying on group or program assignments. An empty alignment population also produces a warning. |
| Failed, exit 2 | Check the named file, reference lengths, input order and output path. For an order conflict, establish one reference order and coordinate-sort the inputs. Partial alignments go under `partial/` when present. Rerun to a new directory. |
| Skipped, exit 3 | Supply SAMtools **and HTSlib 1.24** from a permitted install. If installation is restricted, skip the analysis until the runtime is available. |

The release comparison used SAMtools’ original three-file fixture in both SAM and BAM form. Each produced the 40 expected alignment records and all nine read-group headers. Each matched all 58 upstream comparison lines. The upstream test excludes program **header** lines and compares the program **tags on the reads**. Five dangling input program tags were removed in each format, and the command reported them. Additional tests checked two donors with colliding read-group and program IDs, decreasing coordinates, incompatible reference lengths and an unavailable runtime. [Original regression suite](https://github.com/samtools/samtools/blob/dc71c7274044d1050ccb64901731373ec7e915b6/test/test.pl) · [Comparison and checksums](literature/samtools-merge/QUALIFICATION.json) · [Versioned fixture recovery](literature/samtools-merge/REFERENCE-GCS.json)

The 250-paper review found 52 papers naming SAMtools. Eight report pooling alignments, with the subcommand explicitly named in four. P082 declares the software and edition without specifying the operation. Two references in P114 are URLs for BCFtools documentation. Study-specific data, historical SAMtools versions and other operations, including CRAM conversion, depth and FASTQ export, have their own requirements. [Crosswalk for all 52 papers](literature/omics-2023-2026/samtools-merge-coverage.json)
