# STARsolo cell calls from an existing raw count matrix

Use `starsolo-tools emptydrops` to run the STARsolo EmptyDrops_CR filter in Java 17 or later. It takes raw integer gene counts from one library. No alignment, genome index, STAR installation or proprietary software is required. See [STARsolo mapping and count audits](../starsolo-tools.md) for the separate read-processing workflow.

**Check the inputs and mode before interpreting the calls.** Supply one raw directory containing `matrix.mtx`, `features.tsv` and `barcodes.tsv`. Each may be gzip compressed with a .gz suffix. Keep all feature and barcode rows in matrix order. Each stored coordinate must have one positive integer count. Zero-count columns have no stored entries. Use a single count matrix, with one row per feature and one column per barcode. Filtered inputs, normalized abundance, multi-column counts and multiple pooled libraries cannot establish the appropriate ambient distribution.

## Commands

Use a new output directory each time. The first command applies the paper's named filter to the complete matrix. The second spells out the same defaults. Use the third only for comparison with the original standalone STAR loader.

```sh
java -jar omicsmatic.jar starsolo-tools emptydrops --raw raw --out cells
java -jar omicsmatic.jar starsolo-tools emptydrops --raw raw --parameters 3000,0.99,10,45000,90000,500,0.01,20000,0.01,10000 --out explicit
java -jar omicsmatic.jar starsolo-tools emptydrops --raw raw --mode standalone --out legacy
```

**The mode can change which cells are called.** The default `full` evaluates all nonempty columns. The [standalone STAR matrix loader](https://github.com/alexdobin/STAR/blob/2.7.10a/source/SoloFeature_loadRawMatrix.cpp) leaves its barcode count at the last zero-based index. In `standalone` mode the final nonempty column is omitted from selection and ambient gene detection. Its depth still enters the sorted totals used by the threshold calculation. Check the explicit OMITTED_BY_STAR row and WARNINGS.md. The omitted column can also change calls for other barcodes. This behavior concerns the standalone loader. Do not assume the original study omitted a barcode during read processing.

The ten comma-separated numbers follow [STAR's parameter order](https://github.com/alexdobin/STAR/blob/2.7.9a/source/ParametersSolo.cpp). To override the defaults, supply all ten.

| Position | Default | Meaning |
| --- | ---: | --- |
| 1 | 3000 | Expected cell count used to locate the robust maximum |
| 2 | 0.99 | Percentile of the robust maximum |
| 3 | 10 | Divide the robust maximum by this ratio and round for the initial cutoff |
| 4 | 45000 | First zero-based ambient rank, inclusive |
| 5 | 90000 | Last ambient bound, exclusive |
| 6 | 500 | Minimum UMIs to become a candidate |
| 7 | 0.01 | Minimum fraction of the central initial cell depth, truncated to an integer |
| 8 | 20000 | Maximum number of candidates in rank order |
| 9 | 0.01 | Maximum Benjamini–Hochberg adjusted P value for rescue |
| 10 | 10000 | Monte Carlo replicates |

## Review the result

- `summary.tsv` reports the threshold and the numbers of initial, tested, rescued and retained cells. **RANK_ONLY means no statistical testing took place.** Check the raw input and rank bounds. The output then contains the initial calls only.
- `calls.tsv` includes every original barcode and its one-based column number. Nonempty barcodes are ranked by descending UMI count, then original column. Ranks start at zero. INITIAL rows pass the count threshold. RESCUED and REJECTED rows were tested. UNTESTED, EMPTY and OMITTED_BY_STAR are distinct outcomes. A missing probability means no test was performed.
- `ambient.tsv` is written for tested matrices. The Simple Good–Turing profile uses genes detected across the eligible columns. Reserved singleton mass is shared among detected genes absent from the ambient pool. Inspect warnings for an overlapping ambient interval, a candidate cap or a lack of singletons. With no singletons STAR omits zero-weight genes from simulation and uses a zero log weight for those genes when scoring observations.
- The test uses the [STARsolo multinomial calculation](https://github.com/alexdobin/STAR/blob/2.7.9a/source/SoloFeature_emptyDrops_CR.cpp). It reuses simulated prefixes at each candidate depth. The lower count includes strictly smaller log likelihoods. The Monte Carlo P value adds one to both lower count and replicate count. Adjustment covers only tested candidates.
- `filtered/` contains the feature table, retained barcodes in original order and the corresponding sparse matrix with consecutive column indices. The manifest records the inputs and settings. Never treat a rank-only result or an omitted barcode as a statistical rejection.

**Exit 3 skips a missing prerequisite.** Restore all three input files and retry with a new output path. **Exit 2 indicates a failure.** Check WARNINGS.md or the console, correct the named problem and retry. Fewer than five distinct positive ambient gene counts cannot support the upstream smoothing fit. Counts and individual depth totals must fit positive signed 32-bit integers. If memory is insufficient, check the matrix dimensions and increase the Java heap with -Xmx. Avoid subsampling the library for a production call.

## Evidence

[R046](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) used STARsolo's EmptyDrops_CR during cell calling. The [cellgeni v1.0 script](https://github.com/cellgeni/STARsolo/blob/v1.0/scripts/starsolo_3p_v3.sh) identifies STAR 2.7.9a and requests this filter without overrides. [P160](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/) reports STARsolo 2.7.10a and the filter. An unresolved parameter placeholder prevents exact reconstruction of that command. The validation uses generated integer matrices. It does not reproduce either study's cell population, the Bioconductor DropletUtils algorithm or multiome processing.

Eight controls include a 45,025-column example using defaults, tied ranks, a stringent FDR, a candidate cap, small inputs, a high final column and a range of near-threshold probabilities. The full mode matched 35 raw and adjusted P-value pairs and the selected barcode indices from the original 2.7.9a statistical routine. Its unmodified standalone executable terminated with SIGSEGV after reporting four additional cells on the mixed control. No complete 2.7.9a standalone output was admitted. The [test harness](../../tools/literature/starsolo_emptydrops/probe.cpp) supplies the raw matrix arrays and the verifier adds diagnostic printing to the original routine. Standalone mode matched the complete ordered barcode lists, feature rows and sparse counts in 16 comparisons with unmodified STAR 2.7.10a and 2.7.11b. In the varied control the full mode rescued nine cells and standalone rescued ten.

To reproduce these checks on Linux, put the [pinned release trees](../../tools/literature/starsolo_emptydrops/versions.json) in `releases/2.7.9a`, `releases/2.7.10a` and `releases/2.7.11b`. Keep executable permissions for STAR and use Python 3.11+, g++ with C++14 and Java 17+. Run the [verifier](../../tools/literature/verify_emptydrops.py) from the repository root. The second command supports repeating the Java side on a different platform using the trusted output of the first.

```sh
python tools/literature/verify_emptydrops.py --releases releases --jar omicsmatic.jar --out linux.json --save-reference original.json
python tools/literature/verify_emptydrops.py --reference original.json --jar omicsmatic.jar --out comparison.json
```

For method background see [Lun et al., Genome Biology (2019)](https://doi.org/10.1186/s13059-019-1662-y) and the [STARsolo filter instructions](https://github.com/alexdobin/STAR/blob/2.7.10a/docs/STARsolo.md).
