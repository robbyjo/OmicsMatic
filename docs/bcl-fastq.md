# Convert Illumina base calls to untrimmed FASTQ in Java

Twelve catalog papers report using bcl2fastq to convert base calls or demultiplex pooled libraries. OmicsMatic reads classic per-tile BCL, gzipped per-tile BCL, NextSeq 500/550 lane-aggregated BCL and NovaSeq 6000 version 1 CBCL with four two-bit quality bins. It writes lane-level gzipped FASTQs for one or two template reads, with the original template bases, qualities and observed index tags. The native command runs on Windows and Linux. [Twelve study methods and reported editions](literature/haploreg/BCL2FASTQ-SOURCE-ROLES.json)

```sh
java -jar omicsmatic.jar bcl-fastq --run RUN_FOLDER --sample-sheet SampleSheet.csv \
  --i5-orientation reverse-complement --mismatches 1 --out demultiplexed
```

Choose the i5 orientation according to the sample sheet and sequencing chemistry. Omit that option for unindexed and single-index runs. A minimal v1 dual-index sheet looks like this.

```csv
[Data]
Lane,Sample_ID,index,index2
1,LibraryA,AGCTACGT,TAGCTCGA
1,LibraryB,TTCAGGCA,CCGATATC
```

Supply full-length literal indexes. The default allows one mismatch **per index**, including an observed N. Use `--mismatches 0` for exact matching or `2` if justified by the barcode design. Overlapping mismatch neighborhoods across different samples fail. One unindexed sample per lane can receive all passing reads. The command processes all declared tiles by default. For a deliberately partial run, specify the lanes and tiles explicitly, for example `--lanes 1 --tiles 1101`.

Read `results/tiles.tsv` for raw, passing and undetermined counts and `results/samples.tsv` for per-sample yields. FASTQ headers preserve observed indexes even when the matcher corrects a mismatch. Check `inputs.tsv` for the hashes of the run files actually used.

## Warnings and required actions

- **High undetermined counts require review before downstream analysis.** Confirm the sheet, the literal barcode sequences and the i5 orientation. On the public NovaSeq tile the four released index pairs assigned zero of 3,405,706 passing clusters under exact matching with reverse-complement i5. Four technical control pairs selected from observed reads assigned 46,562. The latter exercise tests routing and provides no evidence of sample identity.
- **A missing passing-filter file stops conversion.** Recover the instrument filter whenever possible. For a documented filter-free input, `--assume-pass true` retains every cluster and records the assumption. PF-only CBCL always requires the original filter.
- **Unsupported input or settings return exit 2.** Inspect stderr and, after output staging has begun, `WARNINGS.md`. Supply complete cycles, the correct LOCS/CLOCS files, a supported quality map and a new output directory. If adapter trimming, UMIs, read masks, NextSeq 1000/2000 CBCL or NovaSeq X processing are required, select a workflow qualified for those settings. Removing an adapter setting changes the analysis to untrimmed conversion.
- **Original bcl2fastq execution is skipped.** Direct execution requires an eligible instrument, dataset and licensed installation. The native conversion has independent public validation. Reproducing a specific study still requires its instrument data, exact edition and settings. [Vendor runtime policy](literature/BCL2FASTQ_RUNTIME_STATUS.md)

## NextSeq 500/550 lane-aggregated BCL

Supply the original run folder and v1 sample sheet with the same command shown above. The converter streams every cycle once per selected lane. It uses the tile IDs and cluster counts from `s_<lane>.bci` to partition the BGZF cycle data, lane filter and lane positions in their physical order. The lane index, cycle headers, filter and LOCS header must agree on the total count. Sequential reading needs no per-cycle seek indexes. A tile selection limits FASTQ output while the converter still checks each stream through its end. [Illumina file format](https://support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/bcl2fastq/bcl2fastq2-v2-17-software-guide-15051736-g.pdf)

The P158 study used BCL Convert 3.9.3 with a NextSeq 500. The original sample sheet and trimming settings remain unresolved. The public qualification repartitioned 673,257 MiSeq clusters into three NextSeq-format tiles. Picard 3.4.0 agreed on sequence, quality and order for all 617,038 passing reads. Picard rounded 832 cluster positions differently by one coordinate unit. Restoring the original tile ID reproduced the complete released bcl2fastq FASTQ digest. Selecting only the middle tile reproduced all 193,903 corresponding records. [Paper and runtime requirements](illumina-study-workflows.md) · [Comparison and checksums](literature/bcl-fastq/NEXTSEQ-LANE.json) · [Reproduction commands](literature/bcl-fastq/reproduce.md#nextseq-lane-layout)

## Comparison with public instrument data

| Public control | Clusters processed | Result |
| --- | ---: | --- |
| MiSeq per-tile BCL with measured PF | 617,038 passing of 673,257 | Full uncompressed FASTQ matched the published bcl2fastq 2.20.0.422 digest, including names, bases and qualities. |
| HiSeq paired reads with 16 technical indexes | 2,136,539 assumed passing | Exact matching assigned 2,063,363. One mismatch assigned 2,079,501. Both complete outputs matched controls derived from Picard reads with end-quality masking disabled. |
| NovaSeq 6000 CBCL with two indexes | 3,405,706 passing of 4,091,904 | Both technical and released-sheet comparisons agreed with Picard on assignments, bases, qualities, observed indexes and order. Exactly 3,994 cluster names differed in coordinate rounding. All native coordinates agreed with the original LOCS values under the MiSeq-validated rounding rule. |

The comparison uses public technical data. The indexed runs were compared with Picard and the unindexed MiSeq run with a published vendor checksum. [Qualification](literature/bcl-fastq/QUALIFICATION.json) · [Reproduce the comparisons](literature/bcl-fastq/reproduce.md)
