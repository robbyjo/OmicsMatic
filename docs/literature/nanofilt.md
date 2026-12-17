# NanoFilt read quality and length filters

[P217, Subjects and methods §2.9](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393691/#p0085)
reports NanoFilt 2.8.0, an inclusive length range of 800–1,800 and a minimum
quality of Q10. The authors applied the filters to human transcript reads.
They do not specify the quality source or exact command. Their downstream
counts cannot establish how many records passed NanoFilt.

P217 first removed adapters with [Porechop 0.2.4](longread-qc.md). Use its audited reads.fastq.gz as the input below. Confirm the status before continuing.

## Run the native Java command

```text
java -jar omicsmatic-0.4.1.jar nanofilt filter --input reads.fastq.gz --length 800 --maxlength 1800 --quality 10 --out new-directory
```

This example uses calculated quality. It needs only Java and existing
FASTQ data. No download, external program, or network connection is needed.
Use the [shared reader](../../src/main/java/org/jlinalg/sequence/FastqIO.java)
format, one unwrapped, four-line IUPAC record per read, with Phred+33
characters from ASCII 33 to 126, up to 10 million positions per read.
Use a plain `+` separator or repeat the title. The writer emits `+` and
keeps input order, full read titles, and duplicate IDs. Input files can be
plain or gzip compressed with the `.gz` suffix. Supply paths and a fresh
directory. Stream piping, wrapped FASTQ, adapter removal and alignment are
outside this command.

### Select the quality source

**A displayed Q10 can fail a Q10 cutoff.** Direct mode converts each
Phred score to an error probability, averages those probabilities with
compensated summation and converts the mean back to Phred with the release’s
two-log expression. The comparison uses the unrounded result. On our
validation platform the uniform Q10 case at length 800 gives
`9.999999999999998` and fails. A summary score of exactly 10 passes. Check
`quality_source` and `mean_qscore` in `decisions.tsv` before interpreting
counts near an integer cutoff. Earlier Python versions or other numerical
libraries may differ at such boundaries.

For reported scores, add `--summary scores.tsv --readtype 1D`. Use a
tab-separated header with `read_id` and `mean_qscore_template` for 1D
or `mean_qscore_2d` for 2D and 1D2. The Java parser treats IDs as literal
text. Use unambiguous identifiers, since pandas may infer numeric or missing
values in an all-numeric or NA-like column. The key is the first token after
`@`, including any `/1` or `/2`. Scores stay in memory indexed by ID.
A duplicate uses the last value and produces a warning. An absent ID uses
calculated FASTQ quality and is marked `fallback`. A present ID with a
missing score (blank, NA, NaN, nan, N/A or null) fails the quality check.

### Other options

| Option | Default | Applied to |
|---|---|---|
| `--length` | 1 | Minimum length after cropping in calculated mode, before cropping in summary mode |
| `--maxlength` | 1,000,000,000,000 | Maximum original length in both modes |
| `--quality` | 0 | Minimum integer threshold for the original record |
| `--minGC`, `--maxGC` | 0, 1 | Inclusive fractions of G and C over the full original length, ignoring case. Disabled in summary mode |
| `--headcrop`, `--tailcrop` | 0, 0 | Number of positions removed from each end of passing records |

Length bounds are inclusive. Use positive integer lengths, nonnegative integer
quality and crop values, and finite GC bounds between zero and one. In summary
mode a crop can leave a retained record empty. Inspect the warning and
`output_length` before using cropped records.

## Results and warnings

* `filtered.fastq` holds passing records. `decisions.tsv` keeps each input
  row with its source, score, individual checks, decision and output length.
  A disabled check passes. `summary.tsv` gives totals. Failure counts overlap
  because one read can fail multiple checks.
* **Read WARNINGS.md and analysis-status.json first.** Inspect duplicate and
  missing IDs, close scores and any ignored limits. `manifest.yaml` includes
  input hashes. Use a fresh output and configuration path on each attempt.
* **NO_RESULT (0)** means no read passed. Inspect the decisions and thresholds.
* **SKIP3 (3)** means a required file was unavailable. Restore access and rerun.
* **FAIL2 (2)** means invalid options, files or output paths. Correct the
  named problem. Failed input checks publish no partial read or decision files.

## Independent comparison

The [verification script](nanofilt/verify.py) runs the installed original
[NanoFilt 2.8.0 distribution](https://pypi.org/project/NanoFilt/2.8.0/)
and the Java package on identical synthetic records. The source archive
SHA-256 is `47f4f4f8be834f011570a8d76d07cc12abe0686c8917607316a8ccfb3e20758c`.
Use Python 3.11+ with the matching NanoFilt executable in the same environment.
The comparison used CPython 3.14.10, Biopython 1.86 and pandas 3.1.2.

```text
python docs/literature/nanofilt/verify.py --reference NanoFilt --java java --jar omicsmatic-0.4.1.jar --out comparison.json
```

All 25 cases agreed on retained FASTQ contents after newline normalization.
Across 2,611 decisions, 1,786 records passed. The maximum observed difference
in calculated quality was zero. The 658-record length and quality grid
retained 415 records using calculated scores and 420 with supplied scores.
These checks use synthetic placeholders. They do not reproduce P217 read counts.
