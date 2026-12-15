# Ancient human DNA damage analysis with PMDtools

Use `pmdtools terminal` to retain aligned fragments with terminal damage and `pmdtools score` to compute per-read postmortem damage likelihoods. Both run in Java. They accept SAM, gzip-compressed SAM and BAM with MD tags. Use the `.bam` extension for binary input. For CRAM, use the matching reference to export MD-tagged SAM or BAM first. [Original method](https://doi.org/10.1073/pnas.1318934111) · [Released source](https://github.com/pontussk/PMDtools/tree/0.60)

## Select damage-bearing reads

```sh
java -jar omicsmatic.jar pmdtools terminal --input human.bam --library single --positions 0,1,2,-1,-2,-3 --out selected
```

The first three positions from the aligned fragment's 5′ end are `0,1,2`. The first three from its 3′ end are `-1,-2,-3`. One qualifying mismatch at any selected position retains the read in `filtered.sam`. Positive and zero positions test C→T after orientation. Negative positions test G→A for double-stranded libraries and C→T for single-stranded libraries. The default is double-stranded. A base exactly at `--min-baseq` passes this terminal test. Use `--min-mapq` to restrict mapping quality.

The Shimao paper reports this three-position selection for twelve individuals with elevated estimated contamination. The authors describe subsequent end masking as a separate processing step. Their Reporting Summary links to a moving branch. The exact command and executed revision remain unspecified. Select the library setting from the preparation records. [Shimao study](https://doi.org/10.1038/s41586-025-09799-x)

## Compute PMD scores

```sh
java -jar omicsmatic.jar pmdtools score --input human.sam.gz --minimum-score 3 --out scored
```

`scores.tsv` records the read name, flag, genomic position, damaged and modern likelihoods, their ratio, the natural log of the ratio, and retention status. With an explicit score bound, the command also writes `filtered.sam`. The lower bound is inclusive and the upper bound is exclusive. Use `--context all|cpg|exclude-cpg|udg-half` to select a supported context. To score alignments carrying `DS:Z:` from the observed bases and MD tags, explicitly supply `--existing-score recompute`. The input is read in file order.

Native comparisons against the released script covered 22 command invocations using controlled human-chromosome alignments in SAM, gzip SAM and BAM. All 4,254 per-read score comparisons agreed within 1.11 × 10⁻¹⁶. Every retained alignment, header and optional tag matched for the tested filters.

## Run an original source edition

```sh
java -jar omicsmatic.jar pmdtools original --operation terminal --edition tag --python python3 --input human.bam --library single --out upstream-selection
java -jar omicsmatic.jar pmdtools original --operation deamination --range 30 --input human.bam --out damage-profile
java -jar omicsmatic.jar pmdtools original --operation first --edition paper-link --python /path/to/pypy2 --input human.bam --out first-position
```

The source archives in the JAR include both GPL-3.0 scripts and their licenses. `tag` runs the released 0.60 source under Python 3. `paper-link` runs the source at the authors’ linked URL on the publication date under Python 2.7 or PyPy2. Each run verifies the script checksum and writes the selected edition and interpreter version to its manifest. The Windows launcher maps the upstream script’s `/dev/null` open to the Windows null device. [Tagged script](https://github.com/pontussk/PMDtools/blob/18b5901e93d417ea91fd675b499e401deadfe3c5/pmdtools.0.60.py) · [Publication-date script](https://github.com/pontussk/PMDtools/blob/cc91fb8d870eadc4566d0bb3fbbc92fa96cd1363/pmdtools.0.60.py)

| Original operation | Output |
| --- | --- |
| `terminal` | `filtered.sam` with alignments passing custom terminal selection |
| `score` | `scores.txt` containing the original four likelihood and score columns |
| `filter` | `filtered.sam` with alignments passing the supplied score bounds |
| `deamination` | `deamination.tsv` with per-position substitution frequencies |
| `first` | `first.txt` with a 5′ C→T frequency and its standard error when the original can report them |

**Warnings and recovery.** Use a new output directory. Exit 3 indicates an unavailable prerequisite. Restore the alignments or the interpreter named in `WARNINGS.md`. To supply missing MD tags, run SAMtools `calmd` with the original alignment reference. Exit 2 indicates an invalid option, malformed input or failed upstream calculation. Inspect `original.log` for the original diagnostic. The tagged script’s first-position calculation can fail on the undefined variable `n`. Use the publication-date edition with Python 2.7 for that statistic. The tagged source can also raise an indexing error when a requested coordinate falls outside a short alignment. Inspect short alignments and record any changes to the input or requested positions. A completed filter can legitimately retain zero reads.
