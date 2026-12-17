# Summarize existing DNA methylation calls

`modcalls` counts existing modified-base calls with the original Linux programs or summarizes a compatible bedMethyl table in Java. [P110](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695648/) describes separate modbam2bed extractions for 6mA and 5mC and a Modkit 6mA analysis on a later sequencing batch. The authors compared thresholds visually. The Methods section does not give a complete threshold grid or measured false-positive rates.

**Read `analysis-status.json` and `WARNINGS.md` before using output.** A table with no valid calls has status `NO_RESULT`. Its fraction is undefined. Do not interpret it as zero methylation.

## Run the original programs

Use a coordinate-sorted BAM with precomputed modification tags and a matching reference FASTA. Supply adjacent `.bam.bai` and `.fai` indexes. Check reference build, chromosome naming and call conventions first. This command does not infer modifications from raw signals.

* **modbam2bed 0.9.1.** Use the [tagged source](https://github.com/epi2me-labs/modbam2bed/tree/v0.9.1) or an executable of that release. On Ubuntu 24.04 the historical Linux package required `libcrypto.so.1.1`, which was absent. The unmodified 0.9.1 source built against system HTSlib 1.19 worked. Check `modbam2bed --version` and its shared libraries.
* **Modkit 0.4.2.** Obtain the [original release](https://github.com/nanoporetech/modkit/releases/tag/v0.4.2) only for uses permitted by [Oxford Nanopore’s research license](https://github.com/nanoporetech/modkit/blob/v0.4.2/LICENCE.txt). This repository does not distribute the runtime. Check `modkit --version`. Use a separately installed executable.

Use a fresh directory for each invocation. An explicit `--executable` overrides lookup by tool name on PATH.

```sh
java -jar omicsmatic.jar modcalls run --tool modbam2bed --mark 6mA \
  --reference ref.fa --bam earlier.bam --out earlier-adenine
java -jar omicsmatic.jar modcalls run --tool modbam2bed --mark 5mC \
  --reference ref.fa --bam earlier.bam --out earlier-cytosine
java -jar omicsmatic.jar modcalls run --tool modkit --mark 6mA \
  --reference ref.fa --bam later.bam --out later-adenine
```

modbam2bed uses the requested mark with the original program’s defaults and adds `-e` for integer counts. The first 11 fields were checked against ordinary bedMethyl output. The Modkit adapter calls `pileup` for AN at offset zero with the paper’s `a:0.995` modification threshold. Its automatic canonical-base probability filter is separate and can change the valid denominator. Inspect `upstream.log` for the settings. Modkit’s cutoff does not apply to modbam2bed.

On the Modkit run only, `--thresholds 0.9,0.995` requests two analyses of the same input. The lower value is an illustrative sensitivity check. The list must contain distinct decimal probabilities in (0,1]. Each run gets its own directory. Use `--threads` and `--timeout` for thread count and per-process time limit in seconds. Defaults are one thread and 3,600 seconds.

## Use an existing table without an external runtime

```sh
java -jar omicsmatic.jar modcalls summarize --tool modbam2bed --mark 5mC \
  --bed earlier-cytosine/run-1/calls.bed --out check-cytosine
java -jar omicsmatic.jar modcalls summarize --tool modkit --mark 6mA \
  --bed later-adenine/run-1/calls.bed --out check-adenine
```

Use a plain UTF-8 tab-separated table in genomic order, one row per site and strand, with no header. This mode cannot verify the original executable, thresholds or inputs. The standard 11-column file lacks the integer breakdown. Do not reconstruct counts from its rounded percentage.

| Format | Source counts used by Java, columns numbered from one |
| --- | --- |
| [modbam2bed extended](https://github.com/epi2me-labs/modbam2bed/blob/v0.9.1/src/counts.c) | 16 columns. Canonical, modified, filtered and alternative-modification counts are in 12, 13, 14 and 16. Column 10 is depth. |
| [Modkit pileup](https://github.com/nanoporetech/modkit/tree/v0.4.2) | 18 columns. Valid coverage, modified, canonical, alternative-modification and failed calls are in 10, 12, 13, 14 and 16. The 6mA code is `a`. |

## Read results

* `run-N/calls.bed` is the unmodified table from upstream execution. `arguments.txt` lists one argument per line. `upstream.log` captures diagnostics. In table-only mode retain the source file.
* `run-N/sites.tsv` gives zero-based half-open coordinates, strand and integer components. Valid calls are the sum of canonical, requested modification and other modification counts. The fraction is the requested count divided by valid calls. Zero valid calls yield `NA`.
* `summary.tsv` pools counts for each run. The pooled fraction weights informative sites by valid coverage. `covered` counts site-strand rows with a positive denominator. Depth and filter categories have different meanings across the programs. Do not pool different batches solely because tables use the same units.
* `manifest.tsv` records SHA-256 checksums. Keep sensitive paths and logs private. Downstream site cutoffs, gene classifications and biological conclusions are outside this command.

**SKIP3, exit 3.** Restore the inputs, reference and indexes or supply the correct executable with its dependencies. If installation is unavailable, skip execution. Analyze existing compatible tables separately.

**FAIL2, exit 2.** Check the reported file, command settings and logs. Discard incomplete output and retry in a new directory after correcting the cause. **Exit 0** still requires checking for `NO_RESULT` and reviewing warnings.

## Verify the comparison

[The comparator](modcalls/verify.py) uses Python 3 and samtools to build an artificial fixture. It runs both releases directly and through the JAR and checks the tables, integer counts, fractions, thresholds and table-only replay. It checks unavailable and mismatched runtimes separately. These synthetic checks do not reproduce study-level results.

```sh
python3 docs/literature/modcalls/verify.py --java /usr/bin/java \
  --jar /path/to/omicsmatic.jar --modbam2bed /path/to/modbam2bed \
  --modkit /path/to/modkit --out comparison.json
```
