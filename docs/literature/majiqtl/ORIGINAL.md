# Original MAJIQTL association and gene testing

P190 identifies MAJIQTL as its splicing-QTL association and gene-level testing software. The public repository had an untagged commit dated December 8, 2024. The adapter checks the exact files from that commit. MAJIQTL operates on previously quantified junctions. MAJIQ is a separate tool for producing splicing measurements. [P190](https://pmc.ncbi.nlm.nih.gov/articles/PMC12626415/) · [MAJIQTL source revision](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/)

## Personal installation

Supply a permitted checkout of revision `624e75ac6f8a7796b4891bca5e79ae95709314c0` through `--source-dir DIR` or `MAJIQTL_SOURCE_DIR`. Each user is responsible for their permission to use the original files. The public tree exposed no standalone license or dependency manifest. The Java distribution includes the wrapper and a checksum manifest. Only the named Python modules, historical bytecode and, for gene testing, the original Gaussian-process model are required from the checkout. The bundled participant-labeled example files are unnecessary.

On Linux x86-64, use a personal CPython 3.9 and run the following from the project root. The installer creates a new environment and checks that a fresh process can load the numerical libraries and Gaussian-process implementation.

```sh
python3 tools/literature/majiqtl/runtime_install.py \
  --python /path/to/python3.9 --prefix "$HOME/envs/majiqtl" --download
export MAJIQTL_PYTHON="$HOME/envs/majiqtl/bin/python"
export MAJIQTL_SOURCE_DIR=/path/to/permitted/majiqtl
```

For offline setup, restore the two exact-generation objects using the commands in ORIGINAL-REFERENCES.json. Unpack the CPython distribution under a private directory (its archive begins with `python/`) and use its `bin/python3.9`. Replace `--download` with `--archives /path/to/majiqtl-python39-dependencies.zip`. The lock contains per-file sizes, upstream URLs and SHA-256 digests for 17 Python wheels and the conda-forge scikit-learn 0.23.2 binary. [Runtime lock](../../../tools/literature/majiqtl/runtime_lock.json) · [Restoration receipt](ORIGINAL-REFERENCES.json)

## Association

```sh
omicsmatic majiqtl associate-original --mode psi --vcf genotypes.vcf.gz \
  --bed psi.bed.gz --window 100000 --window-pos gene --threads 1 --out psi-fit

omicsmatic majiqtl associate-original --mode count --vcf genotypes.vcf.gz \
  --bed junction.bed.gz --total-bed totals.bed.gz --window 100000 \
  --window-pos gene --threads 1 --out count-fit
```

Each BGZF input needs its adjacent `.tbi`. BED columns consist of chromosome, gene start, gene end, junction identifier, gene identifier, strand and one column per sample. Use the authors' encoded junction identifiers for splice-site windows and sGene testing. The count and total files must agree on six annotation columns, sample names and row order. Genotype calls come from `GT`. The source uses sorted shared IDs for the phenotype and VCF. Place VCF samples in that order. Optional `--covariates` selects a tab-separated covariate-by-sample table with the same sorted shared IDs in its header. `--chrom` selects one indexed chromosome. Supported `--window-pos` choices are `gene`, `ss` and `tss`. The adapter defaults to a gene-centered 100,000-bp window and one worker. The bare upstream parser defaults to `ss` and 100 workers.

The PSI path calls the authors' Pearson routine. P190 supplied rank-inverse-normalized measurements for its weighted analysis. Prepare those values before the call when reproducing that study setting. In a single-predictor fit its slope, standard error, t and p can also be checked by ordinary least squares. The count path calls their beta-binomial fit. The source filters sample entries with denominator below two. With covariates it residualizes the response before model fitting, including for counts. The original GT missing-value code is 3. The implementation includes this value when taking the mean and assigns that mean back into an integer array.

`associations.tsv` contains all 16 raw fields with headers. The last field contains a t-statistic in PSI mode or a fit-status value in count mode. Column 13 is the regression coefficient, column 15 its standard error. The source uses distances with its own coordinate offsets. Original bytes and worker ordering are available in `shards/association.N.tmp`. `settings.tsv` includes matched samples, mode, worker count, window and nonfinite or unsuccessful-fit row counts. A successful zero-row file can be genuine when the selected window contains no variants.

## Gene tests

```sh
omicsmatic majiqtl sgene-original --vcf genotypes.vcf.gz --bed psi.bed.gz \
  --association-dir psi-fit --window 100000 --threads 1 --seed 77 --out sgene
omicsmatic majiqtl sgene-fdr --input sgene/genes.tsv --out discovery
```

`--association-dir` reads a completed, gene-centered PSI association run, checks the worker count and window, and compares the recorded VCF, BED and index digests. `--association-prefix` also accepts an external original prefix, for example `runs/psi` for `runs/psi.1.tmp`. Supply matching PSI shards and their original worker count. The score field must carry a t-statistic. The source uses 1,000 correlated null draws and reports one unweighted value and 15 weighted values across its slope grid. `genes.tsv` labels all 24 fields. The raw 24-field output remains in `shards/gene.N.sgene.tmp`. At the last line of each input shard, the release scores the associations accumulated before adding that last line. Shard boundaries therefore matter for source parity.

Without an explicit seed the original program draws a fresh NumPy stream. A user-specified `--seed` uses one worker and the inherited NumPy RNG on POSIX. The project's scientific controls qualify this method on Linux. A reported zero is permitted on the empirical grid. The official GP is executable pickle data. The wrapper checks its exact SHA-256 before invoking the source. The checkout supplies a Python 3.9 bytecode module for the program's otherwise unresolved `qtltools` import. The adapter makes a byte-identical private copy under the standard sourceless import filename. scikit-learn 0.24.2 genuinely failed for this GP under the authors' warning policy. `0.23.2` is the qualified edition.

## Troubleshooting and validation

* Exit 3 (`SKIP3`) indicates an unavailable interpreter, dependency or exact author-source component. Configure `--python` and `--source-dir`, verify the 19 source digests and retry in a new output directory. For gene testing, include the trusted original GP and bytecode.
* Exit 2 (`FAIL2`) indicates an invalid input, incompatible prior run, timeout or original execution failure. Read `WARNINGS.md` and `original.log` when present. Check indexes, sample order, gene window and shard count. `--timeout-seconds` controls the upstream process limit.
* A completed run can retain nonfinite values or a fit-status warning. Inspect `settings.tsv`. Input digests are recorded in `manifest.yaml`.

The comparison driver generates 60 fictional samples with indexed genotypes, junction counts, matched totals, PSI and a covariate. It runs the unmodified author programs directly, then compares raw shards and named exported fields with the packaged commands. The PSI case includes an independent ordinary least-squares calculation. The null experiment uses separate seeds to verify actual changes on the empirical p-value grid. No participant measurements are needed for these controls. [Fixture](../../../tools/literature/majiqtl/runtime_fixture.py) · [Qualification driver](../../../tools/literature/majiqtl/runtime_qualify.py)

On the final distribution, all 244 output rows across ten direct comparisons matched the upstream shards byte for byte. The null-data runs changed with the seed and matched the directly seeded source in each case. The gene results supplied 48 values to `sgene-fdr` and the count results supplied 36 rows to `effect-threshold`. A monomorphic genotype produced three nonfinite beta-binomial fits with source status `2.0`. Ten workers on nine junctions caused the original partitioner to raise `ZeroDivisionError`. Reduce `--threads` to the number of available junctions or fewer, using one worker for small panels. The packaged run kept the traceback and returned exit 2. [Numerical comparisons](ORIGINAL-QUALIFICATION.json) · [Boundary checks](ORIGINAL-BOUNDARIES.json) · [Installation checks](ORIGINAL-INSTALLER.json)
