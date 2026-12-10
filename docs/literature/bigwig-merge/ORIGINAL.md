# Original UCSC bigWigMerge

P113 reports using bigWigMerge with deepTools for EU-seq gene-track visualization, with scaling factors derived from DESeq2. Its Methods omit the Kent release, exact commands and original merge groups. GEO GSE262520 contains 22 processed mouse EU-seq BigWigs. Those condition tracks permit measured comparisons of the software; reproducing the authors’ historical intermediate files requires the original inputs and choices. [P113 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695661/) · [GEO track directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262520/suppl/)

The reference uses two official Linux x86-64 executables. Each prints `bigWigMerge v2`. The historical executable identifies Kent build 479 and was released on March 27, 2025. The second identifies Kent build 506 and was downloaded from the UCSC November 23, 2026 distribution. The archived source listings have identical `bigWigMerge.c` bytes. Their exact executable hashes, source pins, retained license notices and restoration commands are recorded in the reference manifest. [Reference manifest](ORIGINAL-REFERENCES.json) · [Version 479 source](https://github.com/ucscGenomeBrowser/kent/blob/864846249d1323e9d51366ea37d6b3684b0abc9b/src/utils/bigWigMerge/bigWigMerge.c) · [UCSC license](https://github.com/ucscGenomeBrowser/kent/blob/864846249d1323e9d51366ea37d6b3684b0abc9b/LICENSE)

## Reproduce a comparison

Restore the reference ZIP from the generation in the manifest, or omit `--archive` to use the official UCSC download locations. The installer verifies all four binary digests before publishing to a new directory. If a distribution changes or Linux x86-64 is unavailable, the installer exits with **SKIP3** and describes how to recover the pinned controls. Running the native Java merge does not require these external binaries.

```sh
python3 tools/literature/bigwig_merge/runtime_install.py --prefix kent --archive kent-controls.zip
kent/v479/bigWigMerge signal-a.bw signal-b.bw expected.bedGraph
java -jar omicsmatic.jar bigwig-merge --input signal-a.bw --input signal-b.bw --out observed.bedGraph
cmp expected.bedGraph observed.bedGraph
```

Original output is a four-column text bedGraph with zero-based half-open coordinates. To create a binary track, sort the result by chromosome name and start, and use `bedGraphToBigWig` with a matching chromosome sizes file. The original merge requires shared chromosome names to have matching lengths. It permits a chromosome to appear in just one input. Ordinary invocation takes at least two input tracks. In list mode, blank lists produce a successful empty file and singletons are allowed. Paths are whitespace tokens resolved against the current working directory. A token starting with `#` is interpreted as a filename.

## Numerical behavior

The original accumulates stored float32 values in binary64, in input-file order. It clips each individual value above the selected cap before combining tracks. Uncovered bases have value zero; maximum mode starts at zero even where every signal is negative. The original identifies runs of exactly equal values before adding the adjustment once. It writes a run only when its adjusted value strictly exceeds the threshold, which defaults to zero. The `%g` output uses six significant digits. Consequently two separate adjacent runs can print the same adjusted number.

For example, summing inputs with values 2⁸⁰, 1 and −2⁸⁰ yields zero in that order, and summing 2⁸⁰, −2⁸⁰ and 1 yields one. The corrected Java package and both original binaries agreed byte-for-byte on all 2,691 bedGraph rows from 27 deterministic cases. Both Kent releases rejected six invalid requests. Java returned an actionable error and withheld output in each case. A mixed fixed-step/variable-step BigWig exposed an index validation problem in the first Java build. The corrected reader accepts the same real intervals as Kent while checking the actual data coordinates. [Final comparison receipt](ORIGINAL-QUALIFICATION.json) The checks exercise fixed-step, variable-step and overlapping data records, nonfinite signal, sparse and empty chromosomes, chromosome ordering, identical formatted values, and section boundaries.

The complete comparator requires Python with pyBigWig 0.3.25. Its tested environment used NumPy 1.26.4. It generates all synthetic fixtures from source. Pass a new work directory for each run; include the JAR to compare Java as well. [Comparison script](../../../tools/literature/bigwig_merge/runtime_qualify.py)

```sh
python3 tools/literature/bigwig_merge/runtime_qualify.py \
  --tools kent --jar /path/to/omicsmatic.jar --work bigwig-comparison
```
