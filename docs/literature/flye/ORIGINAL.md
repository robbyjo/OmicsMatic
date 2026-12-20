# Run the original Flye assembler

`flye assemble-original` requires a separate Flye installation and its supported Python interpreter. To examine an existing report without installing Flye, use [the Java inspector](NATIVE.md).

P102 (Zhang et al., DOI `10.1038/s41588-024-01957-7`) evaluated Flye 2.4.1 as one of five assemblers for oilseed rape. This example follows the project's ZS9 plastome interval check. The authors did not specify their exact Flye options.

```sh
omicsmatic flye assemble-original --runtime-version 2.4.1 --executable /path/to/flye \
  --reads zs9-interval.fastq.gz --read-type nano-raw --genome-size 50000 \
  --threads 1 --iterations 1 --out zs9-flye
```

Supply one FASTA or FASTQ, optionally ending in `.gz`, or replace `--reads` with `--reads-list` and a text file containing one path per line. Relative paths resolve from the list's directory. Use one read type per run. Version 2.4.1 requires a genome size.

| Requested version | Required version banner |
| --- | --- |
| 2.4.1 (default) | `2.4.1-release` |
| 2.8.1 | `2.8.1-b1676` |
| 2.9-b1768 | `2.9-b1768` |
| 2.9.3 | `2.9.3-b1797` |

The command checks the final FASTA against `assembly_info.txt` and retains both, the GFA and GraphViz graphs, and `flye.log`.

**SKIP3** means no usable result. Check for missing or empty reads, restore the matching executable and interpreter, and review `runtime.log` if present. A header-only report also skips. **FAIL2** means the run or output check failed. Inspect `upstream.log` if available and check read format, coverage and required products. Review `analysis-status.json` and any `WARNINGS.md` before using results. Always retry in a new output directory.
