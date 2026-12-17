# Long-read quality control in P217 and P068

Choose the command for the study and platform. The two operations are independent. Both use original Linux software supplied by the user. Tests use synthetic records only.

| Study | Operation | Evidence and scope |
| --- | --- | --- |
| [P217, TMEM216](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393691/#p0085) | Porechop 0.2.4 trims ends and can split a read into multiple records. | The authors used NanoFilt after Porechop. We use the original trimming defaults with one thread. The paper does not specify every argument. |
| [P068, human recombination](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600919/#Par48) | HiFiAdapterFilt excludes entire flagged CCS reads before alignment. | The release is unspecified. The [study configuration](https://github.com/regevs/recombination/blob/641a4dc53d619138bd99881bd09109f4fe51eb6f/config.md#L11) starts with filtered files. We tested release v3.0.0, whose script identifies itself as 3.0.1. |

## Before running

Use Java 17 or later on Linux and a trusted, unmodified release tree. Keep the tree and its data files together. Supply an existing local four-line FASTQ file, plain or gzip, with unique first-token read IDs, printable ASCII headers without tabs, uppercase ACGTN, Phred+33 quality characters and a final newline. Keep reads within one million bases and headers within 16,384 characters. Use a new output path for every run.

Allow disk space for an uncompressed input copy and upstream results. Porechop also holds the reads in memory. The timeout applies to each external command and defaults to 86,400 seconds. Prerequisite checks have shorter limits. Change it with `--timeout SECONDS`. Use the built JAR path for `$JAR`.

## P217

Build [Porechop 0.2.4](https://github.com/rrwick/Porechop/tree/109e437280436d1ec27e5a5b7a34ffb752176390) with `make` from the release root using a C++ compiler. Make sure Python 3 is on PATH and the runner is executable. We tested Python 3.12.3.

```sh
java -jar "$JAR" longread-qc porechop --input nanopore.fastq.gz \
  --executable "$PORECHOP/porechop-runner.py" --out trimmed
```

The adapter runs the release runner with `-i reads.fastq -o trimmed.fastq --format fastq -t 1`. It checks the number loaded and verifies that the returned sequence and quality strings correspond to ordered intervals of the original read. If Porechop reports no adapters, every input read must be present with unchanged bases and qualities. Check the warnings and status first. If reads remain, the separate [NanoFilt command](nanofilt.md) supports the study's next step.

```sh
java -jar "$JAR" nanofilt filter --input trimmed/reads.fastq.gz \
  --length 800 --maxlength 1800 --quality 10 --out filtered
```

## P068

Use [HiFiAdapterFilt v3.0.0](https://github.com/sheinasim-USDA/HiFiAdapterFilt/tree/7ee9becff1fc3b4fe90f7a00a9d5beb67fec8dfe) including its DB directory, Bash, GNU sed, awk, standard Linux utilities, gzip and NCBI BLAST+ (tested with 2.12.0+). Use a filesystem with execution enabled for the child process check.

```sh
java -jar "$JAR" longread-qc hifi --input ccs.fastq.gz \
  --script "$HIFI/hifiadapterfilt.sh" --blastn "$BLASTN" --out screened
```

The adapter stages `reads.fastq`, invokes the release script with `-p reads -t 1 -o .` and records the actual blastn exit code. It checks the raw matches, blocklist, retained records and reported statistics. The release can remove an extra read if one ID occurs inside another. A disagreement with exact read IDs stops publication. Check the original identifiers before retrying.

## Inspect the result

**Read WARNINGS.md and analysis-status.json before using results.** Check `manifest.yaml` for provenance and the available version and conversion logs for diagnostics. If options or the destination are invalid, see standard error.

| Status | What to do |
| --- | --- |
| completed, exit 0 | Review `summary.tsv` and per-input `decisions.tsv`. No matches produce a warning. Check that the source and platform are correct. The retained output is `reads.fastq.gz`. |
| NO_RESULT, exit 0 | No records remain. Check counts and any available decisions. Stop here. No FASTQ is published. |
| SKIP3, exit 3 | Restore missing files, provide the executable paths or install the named prerequisites where permitted. If installation is unavailable, skip this step. |
| FAIL2, exit 2 | Inspect the error, input layout, release, options and logs. Resolve the cause and retry in a fresh directory. Do not proceed with partial results. |

The decision rows track original and retained length, output count and disposition. HiFiAdapterFilt also produces `reads.stats`, `reads.blocklist` and `reads.contaminant.blastout`. Protect all files that contain read identifiers. These checks cover FASTQ processing only. They do not establish the original study's sample results or cover alignment.

## Reproduce the comparison

From a writable Linux directory, run the [verifier](longread-qc/verify.py) with the same paths. It generates temporary synthetic inputs, runs each original program separately, compares decompressed output bytes and checks no-match, empty, split, partial-ID, failed-child and destination-collision cases. It also checks NanoFilt on the synthetic P217 output.

```sh
python3 -B verify.py --java "$(command -v java)" --jar "$JAR" \
  --porechop "$PORECHOP/porechop-runner.py" --script "$HIFI/hifiadapterfilt.sh" \
  --blastn "$BLASTN" --out comparison.json
```
