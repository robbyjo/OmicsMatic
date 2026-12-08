# Running the authors’ READv2

`readv2 original` runs the unmodified Python program from release 2.1.1. The script identifies itself as v2.01. The application includes the authors’ code and full GPL-3.0 license. [Pinned source and hashes](ORIGINAL-SOURCE.json) · [Method paper](https://doi.org/10.1186/s13059-024-03350-3)

## Runtime and command

Install the Python libraries in a private environment on a Unix-like system with Python 3.12 and a C compiler for PLINKIO. The following versions were tested. If the environment is already installed, pass its interpreter using `--python` or set `OMICSMATIC_READV2_PYTHON`. The fallback is `python3` on the command path.

```sh
python3 -m venv readv2-env
readv2-env/bin/python -m pip install numpy==1.26.4 pandas==2.2.3 matplotlib==3.9.4 plinkio==0.9.8
java -jar omicsmatic-0.4.1.jar readv2 original \
  --bfile /data/panel --out results --python "$PWD/readv2-env/bin/python"
```

Supply a common prefix for the PLINK BED, BIM and FAM files. READv2 uses sample IIDs from the FAM file and supports pseudo-haploid and diploid genotypes. The adapter copies all three inputs into a private working directory. The original program transposes a temporary PLINK fileset beside that copy and removes the transposed files after it finishes.

| Option | Effect |
| --- | --- |
| `--norm-method median\|mean\|max\|value` | Choose the relationship normalization. The default is median. The authors suggest max for trios with two unrelated parents. |
| `--norm-value X` | Supply a positive external P0 normalization value. A nonzero value overrides the selected method as in the source. |
| `--window-size N` | Set the normal window in base pairs. The default is 5,000,000. The first-degree subtype calculation independently uses a fixed 20,000,000 bp window. |
| `--window-est` | Use the mean of window P0 estimates and its standard error. The default uses genome-wide P0 and a block jackknife. |
| `--2pow` | Use the authors’ alternative relationship thresholds. Both flag options also accept an explicit `true` or `false`. |
| `--timeout-seconds N` | Limit the original analysis runtime. By default the analysis runs to completion. |

## Results and recovery

`Read_Results.tsv` contains pair classifications, first-degree subtype, P0, uncertainty, overlapping SNP count and kinship estimates. `meansP0_AncientDNA_normalized_READv2` retains the intermediate pair means. READv2 writes `READ.pdf` for panels with up to 1,000 input pairs. `manifest.yaml` identifies the runtime, input hashes and source arguments. `caller.log` preserves upstream warnings, including pairs with no overlapping SNPs.

**SKIP3** means an input file, the Python interpreter or a required library is unavailable. Read `WARNINGS.md` and `runtime.log`, restore the PLINK input or use the installation command above, then retry in a new output directory. **FAIL2** means the analysis or option validation failed. Read `WARNINGS.md` and `caller.log` when present. A successful run can also carry scientific warnings, including omitted pairs, small-panel median normalization, reported heterozygous calls and numerical warnings.

## Measured example

The standalone release and packaged command produced byte-identical classification tables, pair means and plots in four configurations on the authors’ Srubnaya panel of 14 individuals and 1,151,240 loci. Each configuration compared all 91 pairs. The plot check fixed the PDF creation timestamp for both processes. [Comparison](ORIGINAL-COMPARISON.json) · [Reference generations](ORIGINAL-REFERENCE.json) · [Private archive verification](ORIGINAL-RETENTION.json)

| Normalization and mode | First degree | Third degree | Unrelated |
| --- | ---: | ---: | ---: |
| Median, genome-wide, 5 Mb jackknife blocks | 2 | 0 | 89 |
| Mean, 10 Mb window estimates | 2 | 0 | 89 |
| Maximum, genome-wide, 50 Mb blocks and alternative thresholds | 2 | 12 | 77 |
| External P0 of 0.25, genome-wide, 5 Mb blocks | 2 | 0 | 89 |
