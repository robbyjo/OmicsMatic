# SigProfiler for prepared human tumor measurements

R005 used [SigProfilerSimulator 1.1.4](https://pypi.org/project/SigProfilerSimulator/1.1.4/) and [SigProfilerClusters 1.0.11](https://pypi.org/project/SigProfilerClusters/1.0.11/) to identify clustered mutations and compared kataegis counts between amplification classes. See the [paper and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549044/) and [Figure 1F notebook](https://github.com/hoonbiolab/panecmanuscript2024/blob/a3c05758d4aaf617821477358351d39f4443abc2/python/figures_main/Fig1F.ipynb). The first two commands invoke the original release functions. The last uses Java.

**Before interpreting results**, read `WARNINGS.md` and `analysis-status.json`. Exit 3 (SKIP3) means a required input, interpreter, package or reference is unavailable. If installation is permitted, restore the indicated prerequisite and retry in a new directory. Otherwise skip that analysis. Exit 2 (FAIL2) means check the data, release source, runtime diagnostics or timeout. Discard incomplete results.

## Setup

Use a dedicated environment with Python 3.9.25 for these historical versions. Use trusted local inputs. The [pins](sigprofiler/requirements.txt) cover the engine functions exercised here. Use the original PyPI wheels. Other package functions such as signature extraction are outside this environment. A modern interpreter with different numerical packages can change behavior or fail in the original distance calculation.

```sh
python3.9 -m venv sig-env
sig-env/bin/python -m pip install --no-deps -r docs/literature/sigprofiler/requirements.txt
```

On Windows use `sig-env\Scripts\python.exe`. Use [MatrixGenerator 1.2.4](https://pypi.org/project/SigProfilerMatrixGenerator/1.2.4/) with the matching preinstalled human assembly. Check its `references/chromosomes/tsb/<assembly>/<chrom>.txt` and `tsb_BED/<assembly>/<chrom>_BED_TSB.txt` files. Supply the complete reference for production so regional offsets are meaningful. Use the same assembly for every step. No automatic reference download occurs. The simulation records the hashes of the files used.

## Commands and contracts

Pass each line after `java -jar omicsmatic-<version>.jar`. Use tab-separated text with the exact header names below. Use a fresh output path for each run. The upstream calls accept `--seed 407` and `--timeout 3600` (seconds) as defaults.

```text
sigprofiler simulate --burden burden.tsv --assembly GRCh37 --python sig-env/bin/python --out sim
sigprofiler clusters --observed observed.tsv --null sim/null.tsv --assembly GRCh37 --python sig-env/bin/python --out clusters
sigprofiler overlap --calls clusters/calls.tsv --amplicons amplicons.tsv --out overlap
```

1. Supply **one tumor** per run. Use chromosomes 1–22, X or Y without a prefix. Select GRCh37 or GRCh38. The burden fields are `chrom context count`. Supply each nonzero SBS6144 channel once per chromosome, with strand category N, T, U or B, a colon, and a centered substitution such as `N:AA[C>A]AA`. Provide positive integer counts calculated from the same quality-filtered sample. The simulator uses 100 replicates per chromosome with a chromosome-specific seed offset. Check `references.tsv` and `null.tsv` (simulation, chrom, pos, ref, alt, assembly). Input preparation and context assignment remain upstream.
2. Supply `chrom pos ref alt vaf` with one unique SNV per position, one-based positions, uppercase bases and variant allele fractions in [0,1]. Include at least two calls per represented chromosome. Check that simulation and observed burdens agree by chromosome. The adapter uses the original distance functions, centromere boundaries from the release, corrected sample distances with one-megabase windows and VAF-aware subclassification. Inspect `cutoffs.tsv` for global and regional cutoffs and `calls.tsv` for sample, chrom, pos, class and group. **Version caveats** apply. The density peak computation reuses a simulated sample. Some clustered calls can lack a subclass, including the last group. They are marked `unclassified` and reported separately from `outside`. Verify those calls before interpreting an absence of class 2 events.
3. For a single run the sample label is `TUMOR`. Match it in the amplicon table or consistently relabel each sample before combining runs. Supply `sample amplicon intervals category`. Use unique sample and amplicon pairs with category ecDNA or ChrAmp. Each intervals field is a comma-separated list of one-based closed ranges such as `1:100-150,1:200-250`. Check the coordinate convention before import. Group IDs of class 2 must be unique within each sample across chromosomes. Java takes the span of each group and counts it once per intersected amplicon. See `events.tsv`, `overlaps.tsv` and `rates.tsv`. The denominator is the number of supplied intervals. The transform is log10(1 + events / intervals). Samples absent from the calls table receive NA.

## What was checked

Run [verify.py](sigprofiler/verify.py) under Python 3.11+ with openpyxl. Use `--java` and `--jar` for the application, `--python` for the pinned 3.9 interpreter, `--source` for the directory containing the [public supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549044.1/41588_2024_1949_MOESM3_ESM.xlsx) named `r005.xlsx`, and fresh paths for `--work` and `--receipt`.

* An isolated copy of MatrixGenerator uses a synthetic two-chromosome fixture without modifying the installed reference. Direct-release checks covered all 14,400 simulated substitutions and the 144 observed statuses. The global cutoff was 3,760. Seven class 2 groups contained 42 calls, 21 calls were class 1c, nine were unclassified and 72 were outside clusters. The fixture did not trigger a regional override.
* Of 4,509 workbook rows, 3,085 specified ecDNA or ChrAmp. Ten amplicons contained a zero start and were excluded in full pending coordinate confirmation. An independent calculation verified all links, counts and rates for 3,075 amplicons with 8,470 intervals using **synthetic** events. The analysis-ready event table referenced in the notebook was unavailable. This check cannot establish the study's observed event rates or reproduce its group comparison.
* Missing interpreter and reference checks return 3. Invalid channels and inconsistent assembly labels return 2. The Java tests cover repeated interval hits and unmatched samples.
