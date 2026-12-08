# Original MethylDackel 0.5.2

P174's archived workflow calls `MethylDackel extract` with default filters on a duplicate-marked alignment, then `MethylDackel mbias --txt` for bias by read position. Its environment lists Bioconda build `0.5.2=h047f149_1` and HTSlib 1.11. The adapter executes that historical binary. The study's participant BAMs were unavailable. The scientific comparisons below use independent deposited human whole-genome bisulfite sequencing from GM12878. [Study workflow](https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/blob/bf4280b304215de76843e9d646c92d1e1fa6d106/Snakefile) · [Environment](https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/blob/bf4280b304215de76843e9d646c92d1e1fa6d106/envs/nf.yaml) · [Original release](https://github.com/dpryan79/MethylDackel/tree/8d1a77e2200807e4f8306fd89f70b2367d5789f1)

## Run the commands

Supply a FASTA with an adjacent `.fai`, the coordinate-sorted BAM or CRAM and its index. FASTA names and lengths must match the requested alignment contigs. A new output directory is required for each run. The historical source defaults to minimum MAPQ 10, base quality 5 and, for extract, depth 1.

```sh
java -jar omicsmatic-0.4.1.jar methyldackel original-extract \
  --reference hg38.fa --bam marked.bam --out calls
java -jar omicsmatic-0.4.1.jar methyldackel original-mbias \
  --reference hg38.fa --bam marked.bam --out bias
java -jar omicsmatic-0.4.1.jar methyldackel original-merge-context \
  --reference hg38.fa --calls calls/calls_CpG.bedGraph --out merged
java -jar omicsmatic-0.4.1.jar methyldackel original-per-read \
  --reference hg38.fa --bam marked.bam --out per-read
```

- **Extract** writes `calls_CpG.bedGraph` by default. Each row contains chromosome, zero-based start, exclusive end, integer percent methylated, number methylated and number unmethylated. Use `--contexts CpG,CHG,CHH` for all three contexts, `--merge-context true` for the native extractor's integrated merge, or `--format methylkit` for its unmixed, strand-specific methylKit output.
- **Merge** accepts the original six-column, single-cytosine format, including gzip input, and writes `merged.bedGraph`. Use a separate file for each context to preserve output ordering. Supplying an unknown chromosome to the unmodified C command can produce a partial file and exit successfully. The adapter validates all contigs and coordinates before invoking it.
- **M-bias** writes `mbias.tsv` with strand, read number, one-based read position, and methylated/unmethylated counts. The default also preserves the source SVG plots for strands present. `--no-svg true` requests text only. See `stderr.log` for any original suggested inclusion bounds.
- **Per-read** writes headerless `per-read.tsv` containing read name, chromosome, zero-based alignment start, percent CpG methylation and informative-base count. In this release a read with no informative bases can have percentage 0.0. Use the count to distinguish that case.
- `--regions` accepts a BED of zero-based half-open intervals and `--region` accepts a one-based region string. These restrict calls. For a summary of a complete region from the extracted integer counts, use the separate `methyldackel regions` command.

## Prerequisites and recovery

The original code is MIT-licensed. The [installer](../../../tools/literature/methyldackel/original_setup.py) restores the exact Linux x86-64 binary after checking its publisher checksum. Supply a directory containing the compatible HTSlib 1.11 shared libraries. The pinned BWA-meth runtime in this project supplies them. The [reference receipt](ORIGINAL-REFERENCES.json) gives generation-pinned recovery commands for the source, binary and human reference FASTAs. [Runtime and upstream tests](ORIGINAL-RUNTIME.json)

```sh
python3 tools/literature/methyldackel/original_setup.py \
  /path/to/new-install-work "$HOME/.local/opt/omicsmatic/methyldackel/0.5.2" \
  "$HOME/.local/opt/omicsmatic/bwa-meth/0.2.2/lib"
```

**SKIP3** means a prerequisite such as the executable, FASTA index or BAM index is missing. Restore it, or pass an existing binary via `--executable FILE`. **FAIL2** means an invalid input or source failure prevented a reportable run. A valid empty call table is retained with a warning. When a hexadecimal mask is passed, the original 0.5.2 uses C `atoi` and reads the value as zero. The adapter preserves the source result and prints the effective decimal remedy. On the upstream control, `--require-flags 0xD00` produced 48 calls and `--require-flags 3328` produced zero.

## Measured comparisons

All 37 scientific products from 21 packaged profiles matched their direct originals byte for byte. The comparisons include separate CpG, CHG and CHH tables, integrated and standalone merging, methylKit output, M-bias tables and SVGs, per-read output and region/quality/strand filters. All nine profiles from the original release's test script also passed. [Source products](ORIGINAL-DIRECT.json) · [Packaged comparison and failure controls](ORIGINAL-COMPARISON.json)

| Public human input | CpG sites | CHG sites | CHH sites | M-bias rows | Per-read rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| 512 GM12878 chr1 queries selected from a public ENCODE alignment, realigned with BWA-meth | 61 | 282 | 1,294 | 139 | 342 |
| 25,000 GM12878 read pairs sampled in deposited order, aligned against chr21 | 4,732 | 20,724 | 76,615 | 500 | 8,069 |

An independent count on the chr1 single-end panel walked each retained SAM CIGAR operation, checked GRCh38 sequence, inferred orientation from the single-end flag and applied the quality filters. It matched all 1,637 reported positions and both integer counts at every site. These measurements describe the selected public alignment panels. [Independent check](ORIGINAL-INDEPENDENT.json) · [Input provenance](ORIGINAL-INPUTS.json) · [Private custody](ORIGINAL-RETENTION.json)

The [input restore script](../../../tools/literature/methyldackel/original_inputs.py), [direct runner](../../../tools/literature/methyldackel/original_direct.py), [independent recount](../../../tools/literature/methyldackel/original_count_check.py) and [package comparator](../../../tools/literature/methyldackel/original_compare.py) reproduce the checks.
