# Regional Hi-C contacts and paired BED anchors

`washu contacts` exports the interaction records that a fresh WashU v54.0.4 regional query would pass to its renderer. Supply a complete, local Juicer version 8 map. Read its assembly and zoom choices in `manifest.yaml`. Supplying `--genome` checks the assembly before emitting any records. The public 4DN map stores the internal filename of its chromosome-size table as its genome label. All 24 canonical autosomal and sex chromosome lengths identify GRCh38. The manifest retains both the literal header and its reference-dictionary SHA-256. The P089 printed regions use GRCh38. The separate DpnII and SMC1A HiChIP maps used for the bait-selection analysis use GRCh37.

```sh
java -jar omicsmatic.jar washu contacts --hic 4DNFI1UEG1HD.hic --genome hg38 \
  --region chr9:36520268-37655536 --bin-size auto --normalization NONE --out chr9-contacts
java -jar omicsmatic.jar washu longrange --bed loops.bed.gz --genome hg19 \
  --region chr9:36000001-39000000 --out chr9-anchors
```

Both commands produce `contacts.tsv` with columns `chrom1 start1 end1 chrom2 start2 end2 score`. Colon-form positions are one-based and inclusive. A quoted three-field BED position and all output intervals are zero-based and half-open. The data table precedes the browser's viewport expansion, colour scaling, clipping and pixel rendering.

## Juicer version 8

Queries use the original browser's default normalization `NONE` and automatic BP resolution. The browser takes the first stored bin size for which more than 50 bins fit in the display width, or the finest size if none qualifies. A positive requested size selects the closest available declared resolution. A distance tie keeps the earlier header entry. Provide `--region2` to query a single rectangular pair. Automatic selection then uses the sum of the two displayed spans. To compare contact cells at a particular resolution, specify that bin width.

The original Straw reader selects records whose bin **starts** fall in both intervals. A bin intersecting the left boundary can be omitted, and a returned bin can extend beyond the right boundary. The stored upper triangle is returned once for a square query. File chromosome aliases include the usual addition or removal of `chr` and the `MT` to `chrM` mapping. If the file orders a pair of chromosomes differently from the requested axes, or the first interval lies wholly to the right of the second on the same chromosome, Straw transposes its lookup internally. WashU labels the matrix-order output with the originally requested chromosome names. The native manifest records this and emits a warning. Request chromosome dictionary order and increasing cis coordinates for interpretable rectangular output.

For a requested normalization, the score is the stored contact count divided by the product of the two saved bin factors. A zero or NaN divisor suppresses that pair. A normalization absent from the file's menu yields an empty table. A normalization listed for the file but missing on one selected axis at this resolution returns **raw counts**, as in the original. Warnings identify both outcomes. A missing chromosome or missing pair matrix likewise yields an empty table. A missing zoom within an existing matrix is an error. The native decoder supports v8 BP interaction data. For a different file version, use the original browser route and verify that its reader supports the file. [WashU v54.0.4 HicSource](https://github.com/lidaof/eg-react/blob/97a18543afb410c8b03785a37bd22c88082a45e9/frontend/src/dataSources/HicSource.js) · [Straw 2.0.3](https://www.npmjs.com/package/hic-straw/v/2.0.3)

## Linked BED text

Use TAB-separated `chrom start end mate`, where `mate` has the form `chr2:1000-1500,-2.5`. Coordinates of both stored anchors are already zero-based. The parser retains signed scores, duplicate records and reciprocal rows. A single stored direction can only be fetched through its first anchor. Include reciprocal input rows when both directions should be available. The native path reproduces the original ordinary `longrange` text track with its chromosome-specific hierarchical interval index. The original returns records in matching index buckets, starting with the coarsest bucket, in input order within each bucket. Its smallest bucket spans 16,384 bases. The output and warning report first anchors fetched outside the exact viewport. Mate strings rejected by the source pattern are counted and skipped. With a BED input, the optional genome is a supplied data label. The user must check its assembly against the source. [Original linked-BED parser](https://github.com/lidaof/eg-react/blob/97a18543afb410c8b03785a37bd22c88082a45e9/frontend/src/components/trackConfig/LongRangeTrackConfig.ts) · [Original interval index](https://github.com/lidaof/eg-react/blob/97a18543afb410c8b03785a37bd22c88082a45e9/frontend/src/model/BinIndexer.js)

## Indexed linked BED

Supply both the BGZF data and Tabix BED index to reproduce the browser’s remote indexed-track query against local copies.

```sh
java -jar omicsmatic.jar washu longrange --bed tracks/vRG.arcplot.gz --index tracks/vRG.arcplot.gz.tbi \
  --genome hg38 --region chr11:60858810-61088944 --out glial-links
```

This mode fetches overlapping first anchors using the browser’s zero-based genomic query. Above 100,000 raw candidate rows it keeps index `ceil((i / 100000) * n)` for each zero-based output index `i`, then decodes mate fields. This reproduces the original thinning order, including malformed mates among the retained rows. Reciprocal and duplicate entries retain their stored order. At the deposited P046 viewport the original four glial tracks contain 69 vRG, 66 oRG, 51 oligodendrocyte and 120 microglial links. These are observations from the shared session. [Source Tabix worker](https://github.com/lidaof/eg-react/blob/97a18543afb410c8b03785a37bd22c88082a45e9/frontend/src/dataSources/bed/TabixSource.js) · [Indexed-track comparison](NATIVE-CONTACT-INDEXED.json)

## Independent verification

The JavaScript oracle executes the pinned original contact-source and linked-BED methods and the exact minified Straw library loaded by the browser. It provides local file reads and records the two returned genomic intervals. The public controls cover two genuine hg19 maps and the complete published set of 9,448 GM12878 HiCCUPS loop calls. Each published pair was encoded in both directions with the original observed count as score. Fifteen regional queries compared every output chromosome, coordinate, score and row position. Two source-defined queries returned zero records. The 19,667 records across all queries include repeat observations at different resolutions or normalizations. The supplementary BED control tests the data format independently of P089's contact-map panels. [Full numerical comparison](NATIVE-CONTACT-COMPARISON.json) · [Scientific driver](../../../tools/literature/washu/native_contact_compare.py) · [Original GEO source](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525)
