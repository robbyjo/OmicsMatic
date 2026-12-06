# fgbio UMI grouping and consensus sequencing

Use `fgbio group-native` for P137’s adjacency grouping in Java. The other commands run the original fgbio release selected by `--profile`. P137 uses 1.3.0 for FFPE panel sequencing. P036 uses 2.2.1 for duplex sequencing in normal human tissue. Both profiles accept an existing SAM/BAM at the corresponding stage, so a prepared alignment can be used directly. [P137 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/) · [P036 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190248/)

## Runtime and output

Download the required JAR if installation is permitted. The files can coexist in the same directory. Set `OMICS_JAR` to the packaged OmicsMatic JAR. These examples use a Bash-compatible shell and a new working directory. On Windows, pass the same argument lists to `java.exe`. [fgbio 1.3.0 release](https://github.com/fulcrumgenomics/fgbio/releases/tag/1.3.0) · [fgbio 2.2.1 release](https://github.com/fulcrumgenomics/fgbio/releases/tag/2.2.1)

```bash
set -euo pipefail
curl -fL -o fgbio-1.3.0.jar https://github.com/fulcrumgenomics/fgbio/releases/download/1.3.0/fgbio-1.3.0.jar
curl -fL -o fgbio-2.2.1.jar https://github.com/fulcrumgenomics/fgbio/releases/download/2.2.1/fgbio-2.2.1.jar
printf '%s\n' \
  'f35f0287848516d6ac40eb248cccba9fc39c516aa1cfa05e71a86e67bb3dfd42  fgbio-1.3.0.jar' \
  'bb875e9a9218b841f39bdd007492b56be25b4d112ef7c22311c554b7b60fcd2c  fgbio-2.2.1.jar' | sha256sum -c -
: "${OMICS_JAR:?Set the path to the OmicsMatic JAR}"
p137() { local stage=$1; shift; java -jar "$OMICS_JAR" fgbio "$stage" --profile P137 --jar fgbio-1.3.0.jar "$@"; }
p036() { local stage=$1; shift; java -jar "$OMICS_JAR" fgbio "$stage" --profile P036 --jar fgbio-2.2.1.jar "$@"; }
```

Each invocation needs a new `--out` directory. BAM stages write `output.bam`. Both grouping paths also write `family-size-histogram.txt`. Original stages record the actual argument list, input/output hashes, release identity and output counts in `manifest.yaml`. They stream through all output BAM records and recheck all scientific inputs, the JAR and detected reference sidecars before publication. Use `--java /path/to/java` for a specific original-tool JVM, `--heap-mb N` to set its maximum heap, and `--timeout-seconds N` when a run needs a deadline.

**SKIP3** means the requested input file, upstream JAR or Java executable is unavailable. Supply a readable copy or permitted installation. **FAIL2** means the request, upstream processing, input integrity or output validation failed. Read `WARNINGS.md` and `runtime.log`, correct the cause and retry in a new directory. A valid, empty BAM retains its zero record count and a warning. An index emitted by the original BAM writer is verified and retained under its original filename. ZipperBams requires a sequence dictionary adjacent to the FASTA. If it is missing, create it with `samtools dict -o reference.dict reference.fa` using the same reference. If ZipperBams warns that an input header does not declare query-name order, check that the unmapped and aligned streams genuinely have matching read names in the same order before trusting their restored tags. Duplex QC preserves valid numeric tables if its original R plotting step fails. Check the warning and install Rscript with ggplot2 and scales if permitted.

Both tags ship the MIT project license. The 1.3.0 `GroupReadsByUmi.scala` source carries a separate BSD two-clause notice. The adapter launches the supplied executable as a separate Java process. [1.3.0 license](https://github.com/fulcrumgenomics/fgbio/blob/1.3.0/LICENSE) · [2.2.1 license](https://github.com/fulcrumgenomics/fgbio/blob/2.2.1/LICENSE) · [Grouping source notice](https://github.com/fulcrumgenomics/fgbio/blob/1.3.0/src/main/scala/com/fulcrumgenomics/umi/GroupReadsByUmi.scala)

## P137 FFPE panel sequencing

The authors describe three FASTQ streams and UMI adapters. Obtain their ordering and per-stream read structures from the library metadata. The paper gives the two-read minimum for filtering. fgbio 1.3.0 also requires a minimum for molecular *calling*, whose value the paper leaves unspecified. Supply that value explicitly and retain it with the run. The public EGA description identifies UMI-resolved BAMs. Reconstructing pre-group processing requires an earlier input with the original read/UMI tags. [P137 sequencing methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/) · [EGA dataset](https://ega-archive.org/datasets/EGAD50000001650) · [Original caller](https://github.com/fulcrumgenomics/fgbio/blob/1.3.0/src/main/scala/com/fulcrumgenomics/umi/CallMolecularConsensusReads.scala)

```bash
p137 fastq-to-bam --read1 "$FASTQ1" --read2 "$FASTQ2" --read3 "$FASTQ3" \
  --read-structure1 "$LAYOUT1" --read-structure2 "$LAYOUT2" --read-structure3 "$LAYOUT3" \
  --sample "$SAMPLE" --library "$LIBRARY" --out p137-unmapped
```

Use Picard 2.20.3 SamToFastq, BWA-MEM 0.7.17 against GRCh38/hg38 and Picard MergeBamAlignment, as described in the study. Set `MERGED` to the resulting aligned, UMI-tagged BAM. The native and original commands below take the same input. They assign molecular identifiers using the 1.3.0 adjacency strategy with edit distance 1 and minimum MAPQ 30. Native grouping uses the raw RX tag and mate MQ/MC information on mapped pairs. [P137 sequencing methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/) · [Original grouping](https://github.com/fulcrumgenomics/fgbio/blob/1.3.0/src/main/scala/com/fulcrumgenomics/umi/GroupReadsByUmi.scala)

```bash
java -jar "$OMICS_JAR" fgbio group-native --input "$MERGED" --min-map-q 30 --edits 1 --out p137-native
p137 group --input "$MERGED" --out p137-original
p137 call-molecular --input p137-original/output.bam --min-reads "$CALL_MIN_READS" --out p137-molecular
p137 filter-consensus --input p137-molecular/output.bam --reference "$REF" --out p137-filtered
```

The guide passes the molecular caller’s unmapped BAM to the filter in the published order. For independent controls that remap and restore consensus tags before filtering, record that additional preprocessing step.

The P137 filter requires two contributing reads, masks bases below Q30, and applies maximum read-error, base-error and no-call rates of 0.05, 0.1 and 0.2. The study realigns the filtered sequences before downstream variant calling. [P137 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/)

## P036 duplex sequencing

The module below follows the authors’ stage order. Supply paired 151-base FASTQs, the sample name and flowcell ID, and the appropriate indexed FASTA for BWA and fgbio, together with the reference dictionary. The authors used GRCh38 GCA_000001405.15 with alternate contigs removed and a mapping patch. The exact historical FASTA must be established separately for replay. The original patient reads require EGA authorization. [P036 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190248/) · [EGA dataset](https://ega-archive.org/datasets/EGAD00001015726) · [Released defaults](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/duplex_nf/DuplexPipe/conf/config.conf)

1. Extract 8 UMI bases, skip 1 spacer base and keep 142 template bases from each mate. The default read structure for each mate is `8M1S142T`. The published process concatenates multiple lanes in corresponding R1/R2 order before this stage.
2. Align the templates with BWA-MEM 0.7.17. Use fgbio ZipperBams to restore the original tags and SAMtools 1.19.2 to sort by template coordinate. Raw zipper uses compression level 0.
3. Group with paired strategy, edit distance 1 and minimum MAPQ 10. Run duplex quality metrics on this grouped BAM. [Published workflow graph](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/duplex_nf/DuplexPipe/subworkflows/preprocessing.nf)

```bash
p036 fastq-to-bam --read1 "$R1" --read2 "$R2" --sample "$SAMPLE" --library "$FLOWCELL" --out p036-unmapped
samtools fastq p036-unmapped/output.bam | bwa mem -t "$CPUS" -p -K 150000000 -Y "$REF" - > raw.aligned.sam
p036 zipper --zip-stage raw --input raw.aligned.sam --unmapped p036-unmapped/output.bam --reference "$REF" --out p036-raw-zip
samtools sort --template-coordinate --threads "$CPUS" -o raw.template.bam p036-raw-zip/output.bam
p036 group --input raw.template.bam --out p036-groups
p036 duplex-metrics --input p036-groups/output.bam --out p036-qc
```

4. Call duplex consensus reads with minimum depths 4/2/2, pre-/post-UMI error qualities 45/40, minimum input quality 20 and at most 1,000,000 reads per strand. The released configuration allocates 16 threads on the first attempt. `--threads` allows a different declared worker count.
5. Remap the new unmapped consensus sequences. Zip each alignment to its corresponding original consensus record using both Consensus tag transformations and compression level 1. Filter the mapped consensus records at depths 4/2/2, maximum read/base error rates 0.025/0.05, minimum mean/base Q50/Q60, maximum no-call fraction 0.2 and required single-strand agreement.
6. Query-name sort the filtered records, hard-clip seven 5′ bases from each mate, clip overlapping reads, write coordinate-sorted BAM and build its index with SAMtools. The downstream mappability and variant-calling steps are separate commands in the authors’ pipeline. [Original preprocessing commands](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/duplex_nf/DuplexPipe/modules/preprocessing.nf)

```bash
p036 call-duplex --input p036-groups/output.bam --threads "$CPUS" --out p036-consensus
samtools fastq p036-consensus/output.bam | bwa mem -t "$CPUS" -p -K 150000000 -Y "$REF" - > consensus.aligned.sam
p036 zipper --zip-stage consensus --input consensus.aligned.sam --unmapped p036-consensus/output.bam \
  --reference "$REF" --out p036-consensus-zip
p036 filter-consensus --input p036-consensus-zip/output.bam --reference "$REF" --out p036-filtered
samtools sort -n -o consensus.byname.bam p036-filtered/output.bam
p036 clip --input consensus.byname.bam --reference "$REF" --out p036-clipped
samtools index p036-clipped/output.bam
```

With the pinned 2.2.1 release and the software control input, filtering and clipping also completed using a plain FASTA with neither a .dict nor a .fai sidecar. Zipping succeeded with the dictionary alone. BWA and other alignment or random-access steps have their own index requirements.

The original duplex QC operation writes family size, duplex family size, UMI count, duplex UMI count and yield tables under the `metrics` prefix. It produces `metrics.duplex_qc.pdf` when its R plot completes. Family QC for P036 consumes the paired grouped reads before consensus calling. [Original metrics tool](https://github.com/fulcrumgenomics/fgbio/blob/2.2.1/src/main/scala/com/fulcrumgenomics/umi/CollectDuplexSeqMetrics.scala)

## Verify reference and plotting behavior

Use the completed P036 designed control directory from the stage-comparison script and its chr17 reference directory. The dependency verifier runs the original and packaged stages on identical files with different reference sidecars and an R-free PATH. It checks every ordered BAM record and typed tag, runs an indexed interval lookup, compares numeric QC tables, and records the expected missing-resource warnings. It requires Python 3.11+, Java and SAMtools. [Stage-control source](../../../tools/literature/fgbio/workflow_control.py) · [Dependency verifier](../../../tools/literature/fgbio/dependency_controls.py) · [Observed outcomes](DEPENDENCY-CONTROLS.json)

```bash
python3 tools/literature/fgbio/dependency_controls.py \
  --original-jar fgbio-2.2.1.jar --producer-jar "$OMICS_JAR" --producer-sha256 "$OMICS_SHA256" \
  --fixture "$P036_DESIGNED_CONTROL" --references "$CHR17_REFERENCE_DIR" --out dependency-check
```
