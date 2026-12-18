# DuplexPipe for somatic sequencing

[P036 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190248/) and the [released workflow](https://github.com/oriolpich/normal_tissues_nature_2025/tree/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/duplex_nf/DuplexPipe) describe a human somatic sequencing analysis. OmicsMatic runs a single sample from paired reads through stringent VarDict calls. It also supports resuming at clipped BAM, plus two standalone Java commands for the study-specific filter and counts.

**Read WARNINGS.md, summary.tsv and analysis-status.json before using results.** On SKIP3, restore the named runtime or input if authorized, otherwise skip. On FAIL2, inspect the named logs, layout, reference, BED and permissions. Use a fresh output directory. NO_RESULT indicates an empty result at the reported stage. Keep all individual records and logs private.

## Scope

The released Nextflow workflow calls PostCalling with an undefined vardict_out plus vardict_out_stringent, while its subworkflow declares one input. The Java workflow follows the stringent data path through VarDict, with the released executable versions. No unmodified Nextflow or SLURM run is claimed. Unnormalized VCF records still need annotation and study-specific selection. VEP 109, its cache, SpliceAI and AlphaMissense inputs are outside this command.

Use the study's patched GRCh38 sequence, matching FASTA index, sequence dictionary, BWA index, and the correct four-column BED for historical work. Targets are zero-based and half-open. Use a single sample and library per invocation. Supply mate files already combined in matching lane order if necessary. Verify both identifiers and the read layout. The default structure on both reads is 8M1S142T. Overriding it is recorded as a departure from the study.

## Commands

```sh
java -jar "$JAR" duplexpipe run --read1 "$R1" --read2 "$R2" --sample example --library library1 \
  --reference "$REF" --bed "$BED" --fgbio "$FGBIO" --vardict "$VARDICT" --threads 2 --out called
java -jar "$JAR" duplexpipe resume --bam called/clipped.bam --sample example --reference "$REF" \
  --bed "$BED" --vardict "$VARDICT" --out resumed
java -jar "$JAR" duplexpipe pairs --bam called/clipped.bam --out paired
java -jar "$JAR" duplexpipe counts --pileup one-sample.mpileup.gz --out tallied
```

The full external workflow uses local Linux processes. No scheduler submissions are made. Use --timeout for a per-command limit in seconds. Allow sufficient scratch space for staged FASTQs, alignments and coverage. The two standalone commands run in Java.

* **pairs** checks a coordinate-sorted clipped BAM. It emits proper primary pairs, matching query names and molecular IDs, requiring AS minus XS strictly above 50 on both mates. An absent XS is zero. It writes R1 then R2 on pair completion. **Re-sort before indexing pairs.bam**, even when the original header says coordinate. The external workflow does that automatically with Sambamba, then indexes the sorted filtered.bam.
* **counts** reads a six-column single-sample SAMtools pileup. The original parser counts literal letters in column five, including any indel sequence. The output ALT field is the original depth, and DEPTH is the sum of A, C, G, T and reference symbols. Asterisks are counted as deletions. These tallies can disagree with the input depth. Check `pileup_depth_mismatch_rows`. Avoid interpreting them as an indel-aware variant table.

## Prepare a private runtime

On Linux x86-64, use a private directory and set REPO to the checkout and JAR to the executable OmicsMatic JAR. The [source manifest](duplexpipe/sources.json) pins fgbio 2.2.1, mosdepth 0.3.5, Sambamba 1.0 and the LDC libraries. Only the independent comparison needs the four study scripts. The installer reads the named files from a flat archive directory or fetches them with explicit permission. It verifies size and SHA-256 before use. Keep the scripts and runtime private.

```sh
umask 077
D="$REPO/docs/literature/duplexpipe"
PREFIX="$PWD/duplex-runtime"
VARDICT="$PWD/vardict"
python3 "$D/prepare.py" --prefix "$PREFIX" --archive-dir "$ARCHIVES" --comparison
python3 "$REPO/tools/literature/vardict/setup_runtime.py" --home "$VARDICT" --install --archive "$ARCHIVES/VarDict-1.8.3.zip"
export PATH="$PREFIX/bin:$PATH"
export LD_LIBRARY_PATH="$PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export VARDICT UPSTREAM="$PREFIX/author" FGBIO="$PREFIX/fgbio-2.2.1.jar"
```

For authorized downloads substitute `--download` for the archive option and its value in either command. Omit `--comparison` for normal use. No installation happens inside the analysis. If installation is unavailable, skip the external stages. Java 21, BWA 0.7.17 (Ubuntu package 0.7.17-7), SAMtools 1.19.2, Rscript and Perl were on PATH for validation. Use a Python 3.12 environment with pysam 0.22.1 for the independent checks. The executable version checks and the fgbio and VarDict distribution checks are part of the run. The 1.8.3 VarDictJava distribution can write 1.8.2 in its VCF header. Retain the manifest to identify the release.

## Reproduce the comparison

This is a public software control. The controlled study reads (EGAD00001015726) were unavailable. The test uses the [nf-core test data](https://github.com/nf-core/test-datasets/tree/2ca9f8176f1f40ec1124c5182c58524766c95411). Retrieve chr17.fa, chr17.dict, chr17.fa.fai and both tiny SRR6109255 mates from the source URLs in [REFERENCES.json](fgbio/REFERENCES.json) and verify their sizes and SHA-256 values. In a fresh working directory with those files, build the BWA index once. The independent reference uses [workflow_control.py](../../tools/literature/fgbio/workflow_control.py) and [compare.sh](duplexpipe/compare.sh) to run upstream commands directly.

```sh
set -eu
bwa index chr17.fa
mkdir -p jars/2.2.1
cp "$FGBIO" jars/2.2.1/
export SAMPLE=qcontrol REFERENCE="$PWD/chr17.fa" TARGETS="$PWD/targets.bed"
printf 'chr17\t7660000\t7690000\tTP53_region\n' > "$TARGETS"
R1=SRR6109255_1.fastq.gz
R2=SRR6109255_2.fastq.gz
python3 "$REPO/tools/literature/fgbio/workflow_control.py" --profile P036 --reference "$REFERENCE" \
  --bwa "$(command -v bwa)" --jar-dir jars --read1 "$R1" --read2 "$R2" --rs1 10M1S+T --rs2 10M1S+T --out upstream
bash "$D/compare.sh" upstream/clipped/output.bam direct
java -jar "$JAR" duplexpipe run --read1 "$R1" --read2 "$R2" --sample "$SAMPLE" --library libA \
  --structure 10M1S+T --reference "$REFERENCE" --bed "$TARGETS" --fgbio "$FGBIO" --vardict "$VARDICT" --threads 2 --out observed
python3 "$D/verify.py" --source direct --result observed --out observed.json
java -jar "$JAR" duplexpipe resume --bam direct/clipped.bam --sample "$SAMPLE" --reference "$REFERENCE" \
  --bed "$TARGETS" --vardict "$VARDICT" --threads 2 --out resumed
python3 "$D/verify.py" --source direct --result resumed --out resumed.json
```

The public subset contains 9,901 read pairs with a different layout from P036. Both execution paths agreed with the direct comparison on 24 clipped records, 22 retained records, both BAM indexes, one coverage region, 637 pileup rows and 637 unannotated VCF records. Of the pileup rows, 62 had a counted depth different from the input. These counts describe software behavior and cannot be interpreted as a patient mutation burden. The [verifier](duplexpipe/verify.py) checks ordered alignments and tags, sequence and read group headers, BAI queries, decompressed tables, VCF sample order and record fields. It allows different program headers and compression.

For the default-layout control, create the helper's fixture and use the following files instead in fresh run directories.

```sh
PYTHONPATH="$REPO/tools/literature/fgbio" python3 -B -c 'from pathlib import Path; from workflow_control import fixture; fixture(Path("chr17.fa"), Path("control"))'
R1=control/read1.fastq.gz
R2=control/read2.fastq.gz
export TARGETS="$PWD/control.bed"
printf 'chr17\t7999800\t8016800\tCONTROL\n' > "$TARGETS"
```

Repeat the direct and full commands with both reference read structures set to `8M1S142T` and omit the Java `--structure` option. The six clipped records all fail the flag filter, and the direct filtered BAM is empty. OmicsMatic records **NO_RESULT** and stops before coverage or calling. The verifier explicitly checks this fixture and rejects unexpected downstream output. Do not use that fixture as evidence of sensitivity or as a test of a positive call on the study layout.
