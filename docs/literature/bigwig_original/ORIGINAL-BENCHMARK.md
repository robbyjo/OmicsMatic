# UCSC bigWigToWig comparison

OmicsMatic matched all 55 original UCSC outputs byte for byte. The 34 Java invocations covered the entire released ENCODE track, chromosome and interval selections, repeated and overlapping selections, and compressed and uncompressed examples of all three primary section types. Twenty-one invocations matched both UCSC 479 and 506. Thirteen exercised selectors introduced after 479. [Direct comparisons](ORIGINAL-VS-NATIVE.json) · [Original outputs, exact options and hashes](ORIGINAL-CONTROLS.json)

The whole human track contains plus-strand signal from uniquely mapped microRNA-seq reads in the right atrium auricular region, ENCODE biological replicate 2, GRCh38. Conversion retained 733 variableStep headers and 722,649 signal rows across 42 chromosomes and scaffolds. An independent pyBigWig 0.3.25 reader checked the chromosome, start, end and printed value of every row against the primary bigWig intervals. It also verified all 30 rows of the six small format controls. The original human track is 3,474,030 bytes. The converted WIG is 12,437,241 bytes. [ENCODE file](https://www.encodeproject.org/files/ENCFF648CMZ/) · [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2827470) · [Independent checks](INDEPENDENT-SIGNALS.json) · [GCS generation and restore command](PUBLIC-REFERENCE-GCS.json)

| Stored section | Normal output | Named BED output in UCSC 506 |
| --- | --- | --- |
| bedGraph | Section comment followed by chromosome, zero-based start, exclusive end and value | Chromosome, original start, original end, BED name, value |
| variableStep | Header with span followed by one-based coordinate and value | One-based coordinate, BED name, value |
| fixedStep | Header with one-based start of the first retained item, step and span, followed by one value per row | BED name and value |

**Use the coordinate convention for the selected option.** UCSC's `-chrom`, `-start`, `-end` and BED files use zero-based half-open intervals. The colon form `chr:start-end` in range or positions arguments uses a one-based start. An interval that crosses a selection boundary retains its original span. Overlapping BED requests can emit the same underlying value twice with different names. Output is rounded to the original C `%g` precision. [Tagged conversion code](https://github.com/ucscGenomeBrowser/kent/blob/00daf048d97cc8f1b41731fb726f209e3a9a1588/src/lib/bwgQuery.c)

## Reproduction

The UCSC binaries identify versions 479 and 506. Their SHA-256 digests and download locations are in the original control receipt. The converter and interval-output code agreed across each edition's checked tags. UCSC's current binary download URL can advance to a subsequent edition. If its SHA-256 changes, supply the verified 506 binary under `current/bigWigToWig` in the working directory before replaying this exact comparison. The original utility and library directories use the Kent repository's MIT license. [Tag and source hashes](SOURCE.json) · [UCSC licensing](https://genome.ucsc.edu/license/)

From the project checkout, select an empty private working directory and set `JAR` to the absolute path of the OmicsMatic executable JAR. The independent check requires pyBigWig 0.3.25 and a compatible NumPy installation.

```sh
work=$(mktemp -d)
python3 tools/literature/bigwig_original/controls.py --work "$work"
python3 tools/literature/bigwig_original/check_signals.py --work "$work"
python3 tools/literature/bigwig_original/compare_native.py --work "$work" --jar "$JAR"
```
