# Reproduce the BCL conversion comparisons

Use a fresh Linux directory. Restore the seven source files using their generation-pinned commands and verify the byte length and SHA-256 of each. Obtain the open-source Picard 3.4.0 release JAR and verify its SHA-256 against the qualification. Build the OmicsMatic executable JAR with Gradle `executableJar` and name it `qualified.jar`. Copy the two Python scripts from `tools/literature/bcl_fastq_{controls,compare}.py` into the directory. Python 3.11 or later is required. [Reference generations and hashes](REFERENCE-GCS.json) · [Picard 3.4.0](https://github.com/broadinstitute/picard/releases/tag/3.4.0)

```sh
mkdir run indexed-run nova-run
tar -xzf flowcell.tar.gz -C run
tar -xzf tiny-instrument.tar.gz -C indexed-run
tar -xzf nova.tar.gz -C nova-run
python3 bcl_fastq_controls.py .
mi=run/220422_M11111_0222_000000000-K9H97
hi=indexed-run/cellranger-tiny-bcl-1.2.0
no=nova-run/200624_A00834_0183_BHMTFYDRXX
bcl() { java -jar qualified.jar bcl-fastq "$@"; }
bcl --run "$mi" --sample-sheet flowcell_samplesheet.csv --tiles 1101 --out final-miseq
bcl --run "$hi" --sample-sheet hiseq-groups.csv --assume-pass true --mismatches 0 --out final-hiseq-exact
bcl --run "$hi" --sample-sheet hiseq-groups.csv --assume-pass true --mismatches 1 --out final-hiseq-one
nova() { bcl --run "$no" --lanes 1 --tiles 2101 --i5-orientation reverse-complement --mismatches 0 "$@"; }
nova --sample-sheet nova-control.csv --out final-nova-pairs
nova --sample-sheet nova-untrimmed.csv --out final-nova-sheet
```

The HiSeq source lacks a PF filter. The setup script hard-links the original files into a private comparator directory and creates an all-pass filter there. The 16 technical groups use published E3–H3 index sequences. The NovaSeq control pairs were selected from the first 100,000 observed index pairs and have no assigned biological identities. The separate untrimmed source-sheet control retains its four released pairs. [Published oligo identifiers](https://github.com/10XGenomics/cellranger/blob/669395e208db7ce03354091e271d893074294d28/lib/python/tenkit/sample_index.py)

```sh
pic() { java -Xmx2g -jar picard.jar IlluminaBasecallsToFastq -LANE 1 -READ_NAME_FORMAT CASAVA_1_8 -SORT false -NUM_PROCESSORS 1 -COMPRESS_OUTPUTS true "$@"; }
hp() { pic -BASECALLS_DIR picard-index-input/Data/Intensities/BaseCalls -READ_STRUCTURE 26T8B98T -RUN_BARCODE 905 -FLOWCELL_BARCODE H35KCBCXY -MACHINE_NAME D00547 -APPLY_EAMSS_FILTER false "$@"; }
np() { pic -BASECALLS_DIR "$no/Data/Intensities/BaseCalls" -READ_STRUCTURE 36T10B10B -RUN_BARCODE 183 -FLOWCELL_BARCODE HMTFYDRXX -MACHINE_NAME A00834 "$@"; }
exact=(-MATCH_BARCODES_INLINE true -MAX_MISMATCHES 0 -MIN_MISMATCH_DELTA 1 -MAX_NO_CALLS 0 -MINIMUM_BASE_QUALITY 0)
hp "${exact[@]}" -MULTIPLEX_PARAMS hiseq-raw-multiplex.tsv
hp -OUTPUT_PREFIX picard-hiseq-stream-raw/all
np "${exact[@]}" -MULTIPLEX_PARAMS nova-control-multiplex.tsv
np "${exact[@]}" -MULTIPLEX_PARAMS nova-multiplex.tsv
for c in miseq hiseq-exact hiseq-one nova-pairs nova-sheet; do python3 bcl_fastq_compare.py . "$c" || exit 1; done
```

Run the shell examples with Bash. Picard’s default EAMSS end masking changes HiSeq quality strings. Disable it for the untrimmed quality comparison. With one mismatch, compare the complete unsplit Picard stream against independently enumerated Hamming neighborhoods that count N as a difference. Picard’s permissive no-call matching produced different counts on the original sparse named-index control. The NovaSeq coordinate comparison separately accounts for Picard’s single-precision rounding and checks every native cluster position against the instrument LOCS and filter. The vendor checksum is the nf-core real-run snapshot. [Comparison and control results](QUALIFICATION.json)

## NextSeq lane layout

Start in an empty working directory. Restore `flowcell.tar.gz`, `flowcell_samplesheet.csv` and `vendor-snapshot.json` with the generation-specific commands in the reference manifest. Name the sample sheet `sheet.csv` and the snapshot `vendor.json`. Set `BENCH` to the project’s `tools/literature/nextseq_lane_benchmark.py`, `OMICS` to the packaged OmicsMatic JAR, and `PICARD` to Picard 3.4.0. The benchmark checksums all three inputs before generating the lane layout. [Reference manifest](REFERENCE-GCS.json) · [Picard release](https://github.com/broadinstitute/picard/releases/tag/3.4.0)

```sh
python3 -B "$BENCH" prepare
java -jar "$OMICS" bcl-fastq --run run --sample-sheet sheet.csv --out full
java -jar "$OMICS" bcl-fastq --run run --sample-sheet sheet.csv --tiles 1102 --out subset
mkdir picard-pf
java -Xmx2g -jar "$PICARD" IlluminaBasecallsToFastq \
  -BASECALLS_DIR run/Data/Intensities/BaseCalls -LANE 1 -READ_STRUCTURE 110T \
  -RUN_BARCODE 222 -FLOWCELL_BARCODE 000000000-K9H97 -MACHINE_NAME M11111 \
  -READ_NAME_FORMAT CASAVA_1_8 -SORT false -NUM_PROCESSORS 1 -COMPRESS_OUTPUTS true \
  -APPLY_EAMSS_FILTER false -INCLUDE_NON_PF_READS false -OUTPUT_PREFIX picard-pf/control
python3 -B "$BENCH" compare --picard-fastq picard-pf/control.1.fastq.gz
```

Use the explicit passing-filter setting when comparing Picard with OmicsMatic. Picard’s default includes failed clusters. The comparison also checks tile membership against the original filter and the complete FASTQ against the published vendor digest after restoring the source tile ID. [Expected results](NEXTSEQ-LANE.json)
