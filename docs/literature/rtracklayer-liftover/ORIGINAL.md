# Original R liftOver range conversion

`liftover-r ranges-original` calls `rtracklayer::import.chain` and the package’s `liftOver(GenomicRanges, Chain)` S4 method. It returns every mapped interval, its strand and its original annotation. This operation supports the coordinate conversion in P201’s BLUEPRINT summary-statistic analysis. The paper reported the **liftOver workflow package 1.26.0**. Its DESCRIPTION depends on rtracklayer without specifying an engine version. The historical comparison pairs the workflow with rtracklayer 1.62.0 from the same Bioconductor 3.18 release. A separate comparison exercises rtracklayer 1.72.0 from Bioconductor 3.23. [Historical workflow](https://bioconductor.org/packages/3.18/workflows/html/liftOver.html) · [Historical engine](https://bioconductor.org/packages/3.18/bioc/html/rtracklayer.html) · [Second engine](https://bioconductor.org/packages/3.23/bioc/html/rtracklayer.html)

## Run

The input is UTF-8, unquoted TSV. The first five headers are `id`, `chrom`, `start`, `end`, and `strand`, in that order. Add unique annotation headers after them. Strand accepts `+`, `-` and `*`. The coordinate system is 1-based and closed. A zero-width range has `end = start - 1`; its membership at block boundaries follows the original IRanges overlap rules. Each input row has its own identity. Duplicate or empty IDs, empty annotation fields and literal text such as `NA` are preserved.

```sh
java -jar omicsmatic.jar liftover-r ranges-original \
  --input ranges.tsv --chain hg19ToHg38.over.chain.gz --out hg38-results \
  --edition 1.62.0 --rscript /path/to/Rscript --r-library /path/to/private-library
```

Select a chain matching the input assembly and desired destination. The adapter recognizes gzip/BGZF by its magic bytes and decompresses it into temporary storage for the original reader. It passes exact chromosome labels to R. By default, `import.chain` excludes a block if either chromosome name contains an underscore. Set `--exclude none` to include all records or `--exclude TEXT` to exclude a literal substring on either side of the chain. A tab passed internally for `none` cannot appear inside a valid chain chromosome token. The released C API treats its exclusion parameter as a single string. Passing an empty string matches every chromosome.

`counts.tsv` contains `input_row, id, mappings` for every input row. `ranges.tsv` contains `input_row, id, hit, chrom, start, end, strand`, followed by the supplied annotation. Row and hit numbers start at one. A spanning range can yield separate aligned pieces, including pieces on another chromosome or in reverse orientation. Each mapped piece carries its originating metadata. An input containing only the header or only unmapped ranges produces header-only `ranges.tsv`. `settings.tsv` records the actual R and package versions, applied exclusion and map counts. Input hashes are in `analysis-status.json`; original messages are in `original.log`.

## Install and restore

For an existing personal installation, select its exact engine using `--edition` and point `--rscript` and optionally `--r-library` to it. The same choices can be supplied through `LIFTOVER_R_RSCRIPT` and `LIFTOVER_R_LIBRARY`. The historical environment used R 4.3.3 and Bioconductor 3.18; the second environment used R 4.6.2. The dependency versions loaded by each verified private installation are in the installation receipt. [Existing project R setup](../../rtracklayer.md) · [Installer and namespace checks](ORIGINAL-INSTALLER.json)

For the complete historical GWAS vignette environment, the explicit Linux lock lists every Conda archive and its MD5. The workflow reference manifest records the five annotation source tarballs against the exact Bioconda registry MD5 and complete GCS readback. Restore these sources to one directory and supply its absolute file URL through `GALAXY_BIOARCHIVE_MIRROR` when a Bioconda post-link script needs a local mirror. Create a new prefix using `micromamba create --no-rc -p NEW_PREFIX -f workflow-linux64.lock`, then run `NEW_PREFIX/bin/R CMD INSTALL liftOver_1.26.0.tar.gz` with the verified workflow tarball. [Workflow environment](WORKFLOW-ENVIRONMENT.json) · [Linux package lock](workflow-linux64.lock)

The source installer accepts a compatible R and its Bioconductor dependencies, a C/C++ toolchain and the system development libraries rtracklayer requires. On Linux, the historical source builds with GNU C17. An existing Conda environment containing the zlib runtime alone can supply its matching development headers from the recorded conda-forge archive. The installer puts headers and the linker alias in a temporary directory. It verifies the source SHA-256, creates a new private library and checks the installed namespace and edition in a fresh R process. Bioconductor source downloads are also available through `--download`. To restore the locally tested archive mode, use the generation-qualified copy commands in the reference manifest to populate an archive directory, then run the following command with your matching R. [Source and restore manifest](ORIGINAL-REFERENCES.json)

```sh
python3 tools/literature/rtracklayer_liftover/runtime_install.py \
  --edition 1.62.0 --rscript /path/to/R-4.3/bin/Rscript \
  --archives /path/to/restored-archives --library /path/to/new-rtracklayer-1.62.0
```

The liftOver workflow package declares Artistic-2.0. The rtracklayer package declares Artistic-2.0 plus its LICENSE file, which sets out separate terms for its Kent code. Users installing or distributing the engine should check those terms for their intended use and obtain any applicable license. The application JAR supplies the adapter. The client provides their R installation and chain. [Upstream release source](https://bioconductor.org/packages/3.18/bioc/src/contrib/rtracklayer_1.62.0.tar.gz)

## Diagnostics and validation

Exit 3 indicates an unavailable interpreter, library or requested engine edition. Select a working R executable and private library, then retry into a new directory. Exit 2 indicates invalid input, a parse or execution error, or timeout. The immutable upstream chain reader expects a separator after a terminal block, even at EOF. A read ending immediately after the terminal size line produces `incomplete block`. Check the chain against the provider’s checksum, and inspect `original.log` and `WARNINGS.md`. Valid unmapped rows and multiple hits produce completed tables with explanatory warnings.

The release comparison executes a separate R program against the same chain and ranges and traverses each element of the returned GRangesList. The controls include one-to-many and split overlaps, both orientation fields, all strand symbols, gap and boundary intervals, duplicate IDs, a header-only input, literal exclusions and the released human gene annotation example. Its 31 source features on chromosomes 10 and 12 are from the released hg19 GFF3; the reference uses the generation-pinned UCSC hg19-to-hg38 chain. These checks quantify software behavior. The tagged Bioconductor workflow vignette uses a different public catalogue and the reverse assembly direction. [Direct oracle](../../../tools/literature/rtracklayer_liftover/runtime_reference.R) · [Complete replay](../../../tools/literature/rtracklayer_liftover/runtime_qualify.py) · [Comparison receipt](ORIGINAL-QUALIFICATION.json)
