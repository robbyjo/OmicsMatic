# Native BCL Convert demultiplexing

Use `bcl-convert demultiplex` for a classic per-tile BCL run or a NextSeq 500/550 lane-aggregated BCL run with an Illumina sample sheet. The native Java command reads the measured passing-filter and cluster coordinates, selects cycles, matches observed indexes and writes lane-level gzipped FASTQ. Use these outputs for downstream analysis after reviewing assignment counts. [Illumina BCL Convert 3.6.3 guide](https://www.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/bcl_convert/bcl-convert-v3-6-3-software-guide-1000000163593-00.pdf), [Illumina analysis methods](https://support-docs.illumina.com/SW/BCL_Convert/Content/SW/BCLConvert/AnalysisBehavior_swBCL.htm)

```sh
java -jar omicsmatic.jar bcl-convert demultiplex \
  --run-folder /data/run --sample-sheet /data/SampleSheet.csv \
  --i5-orientation reverse-complement --out converted --no-config --no-log
```

Choose the i5 orientation from the sequencer chemistry and sheet preparation. Omit `--i5-orientation` on unindexed or single-index runs. A lane column restricts processing to represented lanes. Use `--lanes 1,2` and `--tiles 1101` to analyze an intentional subset.

The following technical v2 sheet describes 31 template cycles, 7 i7 cycles, 6 i5 cycles and 66 template cycles. It retains 28 and 63 template bases, respectively. The three retained i7 bases permit one mismatch. The three retained i5 bases require an exact match. Replace these settings with your run’s physical lengths and intended barcodes. The documented older-release collision rule accepts barcode pairs that are distinguishable on either index given both mismatch tolerances. [Illumina collision rules across releases](https://support.illumina.com/content/dam/illumina-support/documents/downloads/software/dragen/release-notes/bcl-convert/200017777_01_BCL_Convert_v3.10.5_Customer_Release_Notes.pdf)

```csv
[Header]
FileFormatVersion,2
[BCLConvert_Settings]
OverrideCycles,N2Y28N1;N2I3N2;N1I3N2;N1Y63N2
BarcodeMismatchesIndex1,1
BarcodeMismatchesIndex2,0
[BCLConvert_Data]
Lane,Sample_ID,index,index2
1,ControlA,AAA,CCC
1,ControlB,TTT,GGG
```

The command also accepts v1 sheets with `[Settings]` and `[Data]`. A mask must span every physical read with one retained template (`Y`) or index (`I`) segment, optionally clipped by `N` at either end. The default uses all physical cycles. Each index defaults to one mismatch. The sample sheet and physical cycle lengths are checked together. Mixed per-sample masks, UMI extraction, adapter trimming and sample-project routing require a workflow that supports those settings.

**Check `WARNINGS.md` and `results/samples.tsv` before assigning biological meaning to a barcode.** Reads outside all permitted index neighborhoods go to `Undetermined`. The FASTQ header retains the observed index. `results/tiles.tsv` records raw, passing and unassigned counts per tile. `cycle-plan.tsv` records the retained range. `inputs.tsv` records checksums for the original input files.

**SKIP3** means a required resource is missing or the run uses CBCL. For a NextSeq 1000/2000 CBCL run, use the original adapter with an eligible runtime and run folder. **FAIL2** means an input, sample sheet, setting or output failed validation. Read the diagnostics, correct the named input and choose a new output directory. The earlier `bcl-fastq` command retains its independent NovaSeq 6000 CBCL scope. [Original BCL conversion guide](../../bcl-fastq.md)

## Independent qualification

The public nf-core MiSeq run has 673,257 clusters on one tile and 617,038 passing reads. Its original v1 sheet has a single unindexed sample, Sample1, and the run carries 110 template cycles. The complete FASTQ is compared after gzip decompression. Its MD5 is `0675fb6365322eaafb33c0f8e862b54b` in published BCL Convert 4.2.7, 4.3.6 and 4.3.13 snapshots. The earlier 4.0.3 snapshot records `0a0341e2990b4fa1d9ad4b4c603144c1`; the source of that discrepancy is unresolved. The comparison uses public upstream output fingerprints. The original 3.6.3 and 3.9.3 study conversions remain skipped. [4.2.7 snapshot](https://github.com/nf-core/modules/blob/29eb51e782b783b91f62302876c3b1d9dc336885/modules/nf-core/bclconvert/tests/main.nf.test.snap), [4.3.6 snapshot](https://github.com/nf-core/modules/blob/54cd970e633efbd6adab9fc5610dd280e50ab32c/modules/nf-core/bclconvert/tests/main.nf.test.snap), [4.3.13 snapshot](https://github.com/nf-core/modules/blob/27cceb2eb8aa959d4a8819caab886386a59a3789/modules/nf-core/bclconvert/tests/main.nf.test.snap), [4.0.3 snapshot](https://github.com/nf-core/modules/blob/bb0fc446bbf417c1fc48e5663e06cbb4e5e42b34/modules/nf-core/bclconvert/tests/main.nf.test.snap)

For cycle clipping and two-index routing, the comparator repartitions the same measured BCL calls into two templates and two technical indexes. It also writes a three-tile NextSeq-style lane. An independent Python decoder reads the original base calls, filter and positions and calculates every expected four-line FASTQ record. It checks uncompressed SHA-256 values separately by sample and read, both asymmetric mismatch settings, and the 193,903 passing clusters in the middle tile. Control labels in this comparison have no biological sample assignment. A previous Picard 3.4.0 check of the untrimmed lane found matching sequences, qualities and order for all 617,038 passing reads, with 832 coordinate-rounding differences. [Packaged native comparisons](NATIVE-VALIDATION.json), [earlier Picard comparison](../bcl-fastq/NEXTSEQ-LANE.json), [paper-specific checks](PAPERS.md)

## Reproduce

Restore `flowcell.tar.gz` and `flowcell_samplesheet.csv` from the existing MiSeq reference receipt into a fresh input directory. Restore the four original vendor snapshot files into its `vendor-snapshots/` subdirectory. The two receipts give exact object generations, checksums and restore commands. [MiSeq input generations](../bcl-fastq/REFERENCE-GCS.json), [vendor snapshot generations](NATIVE-REFERENCES.json)

```sh
python tools/literature/bcl_convert/native_comparison.py prepare --source INPUTS --work NEW_WORK
python tools/literature/bcl_convert/native_comparison.py run --source INPUTS --work NEW_WORK --jar omicsmatic.jar
python tools/literature/bcl_convert/native_comparison.py verify --source INPUTS --work NEW_WORK --jar omicsmatic.jar
```

The prepare step uses hard links within `NEW_WORK` to preserve the original base calls while testing a different read layout. The verification step writes `qualified.json` with the JAR SHA-256, sample counts and output checksums.
