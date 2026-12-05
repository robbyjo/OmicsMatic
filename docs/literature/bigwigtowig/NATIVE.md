# Native bigWigToWig

`bigwig-to-wig` exports the full-resolution signal from a local BigWig v4 to a new UTF-8 WIG file. It runs in Java and reads each selected block from the raw-data index. Chromosomes follow the disk chromosome tree in a whole-file export.

```sh
java -jar omicsmatic.jar bigwig-to-wig --input heart.bw --out heart.wig
java -jar omicsmatic.jar bigwig-to-wig --input heart.bw --out region.wig --chrom chr1 --start 1000 --end 2000
java -jar omicsmatic.jar bigwig-to-wig --input heart.bw --out ranges.wig --range "chr1 1000 2000" --range chr2:101-200
java -jar omicsmatic.jar bigwig-to-wig --input heart.bw --out named.tsv --bed regions.bed
```

Use zero-based, half-open intervals with `--start`, `--end` and BED coordinates. In `chr:start-end` syntax both endpoints are one-based and inclusive. `--positions` takes one such region per line. Supply region files as plain UTF-8 text. Multiple requested regions sort by chromosome and start. If the regions overlap, each can emit the same signal. `--skip-chrom-check` permits unknown chromosomes and endpoints beyond chromosome length. An unknown chromosome then emits no rows.

| Raw encoding | Whole-file or unnamed range output | BED4 named output |
| --- | --- | --- |
| bedGraph | `#bedGraph section` with original section bounds, then chromosome, zero-based start, end and value | chromosome, start, end, name, value |
| variableStep | `variableStep` header with span, then one-based position and value | one-based position, name, value |
| fixedStep | header with first selected one-based start, step and span, then one value per line | name, value |

An interval crossing a query boundary retains its original bounds. When the query hits a gap inside an indexed bedGraph or variableStep block, UCSC can emit its section header alone. A fixedStep header requires a selected value. Values follow the C `%g` convention with six significant digits and retain signed zero. Rounded WIG text can lose precision from the stored float32 signal.

For file or permission errors the command reports `FAIL2` or `SKIP3` on standard error and leaves the destination unpublished. Use a readable local BigWig and a new path in a writable directory. An existing output file is preserved. The shared reader supports both byte orders, raw or zlib-compressed data, blocks up to 64 MiB, 100,000 chromosomes and up to 10 million indexed blocks. Original UCSC source defines the conversion and newer selection modes. [UCSC v479 converter](https://github.com/ucscGenomeBrowser/kent/blob/864846249d1323e9d51366ea37d6b3684b0abc9b/src/utils/bigWigToWig/bigWigToWig.c) · [UCSC v506 block output](https://github.com/ucscGenomeBrowser/kent/blob/00daf048d97cc8f1b41731fb726f209e3a9a1588/src/lib/bwgQuery.c) · [UCSC v506 region selection](https://github.com/ucscGenomeBrowser/kent/blob/00daf048d97cc8f1b41731fb726f209e3a9a1588/src/lib/bigBedCmdSupport.c)
