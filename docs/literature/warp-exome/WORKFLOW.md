# Broad WARP single-sample germline exome workflow

Use `warp-exome` to process one human exome with the released Broad workflow, call gVCFs from a prepared BAM, or run selected tasks individually. Choose **3.0.0** for the Genes & Health study (P168) and **3.0.4** for the HDAC3 study (P230). Each version ships with its original WDL, transitive imports, and BSD license. The full workflow produces a single-sample alignment, variant calls, and quality metrics. Joint genotyping, pQTL association tests, trio de novo inference, and Sanger confirmation take place downstream. [Broad workflow guide](https://broadinstitute.github.io/warp/docs/Pipelines/Exome_Germline_Single_Sample_Pipeline/README) · [Genes & Health paper](https://doi.org/10.1038/s41588-026-02697-6) · [HDAC3 paper](https://doi.org/10.1016/j.ajhg.2024.06.015)

## Prepare the inputs

Use a version of WOMtool and Cromwell compatible with WDL 1.0. Version 85 was used for qualification. Use a Cromwell backend capable of running the images named in the selected release, with permission to read your sample and references. Select the JVM for these engines with `--engine-java` if your OmicsMatic and Cromwell installations use different JVMs. [Cromwell release 85](https://github.com/broadinstitute/cromwell/releases/tag/85) · [WOMtool guide](https://cromwell.readthedocs.io/en/stable/WOMtool/)

```sh
java -jar omicsmatic.jar warp-exome validate-original \
  --release 3.0.4 --womtool-jar /opt/cromwell/womtool-85.jar --out exome-schema
```

Fill in `inputs.template.json` in a separate file. The complete workflow takes sample information and unmapped BAMs, reference FASTA and indices, known sites, contamination resources, capture targets and baits, and scatter settings. Use Broad's release-specific example for the nested JSON structures. Match the genome assembly, contig names, and capture design. A successful schema check establishes that WOMtool accepts the input document. The backend checks access to cloud objects and container images when it runs. [3.0.0 source and inputs](https://github.com/broadinstitute/warp/tree/02febb52a10c859918760a38b15fac6f7ef3eeea/pipelines/broad/dna_seq/germline/single_sample/exome) · [3.0.4 source and inputs](https://github.com/broadinstitute/warp/tree/6d22b41e75a0486f5d15a183d40e5ba1053de33e/pipelines/broad/dna_seq/germline/single_sample/exome)

```sh
java -jar omicsmatic.jar warp-exome validate-original \
  --release 3.0.4 --inputs sample.json \
  --womtool-jar /opt/cromwell/womtool-85.jar --out sample-schema

java -jar omicsmatic.jar warp-exome run-original \
  --release 3.0.4 --inputs sample.json --config backend.conf \
  --cromwell-jar /opt/cromwell/cromwell-85.jar --out sample-results
```

Set `WARP_WOMTOOL_JAR` or `WARP_CROMWELL_JAR` to reuse an installed engine across runs. Local WDL File paths are relative to the input JSON directory. Keep `gs://` paths for a backend configured for Google Cloud Storage. `--options` accepts a Cromwell workflow-options JSON file, and `--timeout-seconds` sets the maximum runtime of each engine invocation. Give every attempt a fresh output directory. [Cromwell command line](https://cromwell.readthedocs.io/en/stable/CommandLine/)

## Select a workflow or task

| `--entry` | Input namespace | Scientific operation |
|---|---|---|
| `exome` (default) | `ExomeGermlineSingleSample.` | Complete original single-sample workflow from unmapped BAMs |
| `bam-to-gvcf` | `VariantCalling.` | Original variant-calling subworkflow starting from a prepared BAM and index |
| `contamination-resources` | `WarpTask.` | Select matching rows in the contamination BED, UD, and mu resources |
| `check-contamination` | `WarpTask.` | Original VerifyBamID contamination task using the release-specific runtime |
| `scatter` | `WarpTask.` | Split the calling intervals with the released Picard task |
| `haplotype-caller` | `WarpTask.` | Run the released GATK HaplotypeCaller task on one interval list |
| `merge-vcfs` | `WarpTask.` | Merge variant-call shards and create the output index |

Pass the same `--entry` during template generation, validation and execution. For instance, the scatter entry needs `WarpTask.interval_list`, `WarpTask.scatter_count`, and `WarpTask.break_bands_at_multiples_of`. Three steps also have native Java implementations, with source-matched coordinate, threshold and sharding behavior. [Native commands and examples](NATIVE.md)

## What the public exome benchmark measures

On the public NA12878 exome, the released HaplotypeCaller tasks and the OmicsMatic adapter produced the same 10,658 indexed gVCF records across 257 chromosome 20 target intervals. The original variant-calling subworkflow also ran scatter, two caller shards, merge, gVCF reblocking, validation and Picard metrics. These checks exercise the workflow starting from an aligned human exome. Replaying the two papers from their original patient reads requires access to their study-specific sequencing inputs. [Public exome acquisition](../../../tools/literature/warp_exome/original_benchmark.py) · [Paper results and access conditions](PAPERS.md)

An independent comparison intersected those targets with Genome in a Bottle v4.2.1 high-confidence regions. There were 328 benchmark and 219 called nonreference genotypes. At the 194 shared position/reference-allele keys, 186 unordered diploid genotypes matched and eight differed. This comparison uses literal variant representations. VerifyBamID rejected chromosome 20 alone for too few markers. With the complete public exome, 9,459 markers passed its check. For both WARP releases, the packaged run reproduced all 19 columns of the original output byte for byte, and the adjusted contamination estimate matched the Java calculation exactly. If the marker check fails on your sample, inspect the capture design, alignment, and reference panel before using a contamination estimate. [Original execution and benchmark details](ORIGINAL-COMPARISON.json)

## Inspect the results or recover a skipped run

- **Exit 0.** For an execution, read `outputs.json` for the original WDL output names. Local file paths in that JSON resolve relative to the results directory. File arrays preserve Cromwell's order, including identically named files from different shards. Remote outputs retain their URI. Verify their cloud generation and checksum before moving or deleting a remote output.
- **Exit 3 — dependency or input unavailable.** Read `WARNINGS.md`. Supply the named input or engine, or restore the required container backend or storage access. Rerun in a new output directory. The two papers' patient alignments require authorized data access to replay their individual calls.
- **Exit 2 — invalid input or execution failure.** Check `WARNINGS.md`, engine stdout and stderr, and `task-diagnostics.txt` or `cromwell-metadata.json` when produced. Correct the input, workflow version, backend configuration, or failing task before retrying. Scientific products are published after successful completion.

Keep manifests, input templates, engine logs, and Cromwell metadata with the study's access controls. They can contain sample names, storage paths, and backend details. The publication receipts for this toolbox use public benchmark data and aggregate study checks. [Source inventory and digests](SOURCES.json) · [Catalog evidence for the two studies](PAPERS-SOURCE-ROLES.json)
