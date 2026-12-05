# SnapATAC2 fragment QC and tile counts in Java

Use `snapatac2 qc-native` with a fragment file, chromosome lengths and a GTF or GFF from the same genome assembly. The command reads plain UTF-8 text and files ending in `.gz`. It accepts coordinate-sorted and barcode-sorted fragments. Large unsorted inputs spill to disk during barcode grouping. Keep free space for the temporary sort and the sparse matrix entries.

```sh
java -jar omicsmatic.jar snapatac2 qc-native \
  --version 2.4.0 --fragments fragments.tsv.gz \
  --chrom-sizes hg38.chrom.sizes --annotation genes.gtf.gz \
  --min-fragments 1000 --min-tsse 10 --bin-size 500 --out qc-tiles
```

Supply fragment chromosome, zero-based start, exclusive end, barcode and read multiplicity as tab-separated fields. The 1.99.99.3 BED reader requires an integer multiplicity from 1 through 1,000. The 2.4.0 reader accepts an unsigned 32-bit multiplicity, defaults a missing or `.` field to one, and recognizes a sixth strand field. Paired fragments (absent strand or `.`) produce insertions at start and end minus one. A one-base pair interval contributes two co-located insertions. A forward-strand single-end record contributes its start, a reverse-strand record its end minus one. Legacy 1.99.99.3 reads its five BED fields and treats each row as paired. The coordinates supplied to this operation must already include any shifts needed during upstream alignment processing.

## QC and filtering

`results/qc.tsv` has one row per input barcode in lexical Unicode order, including barcodes below the filter thresholds. `n_fragment` counts nonmitochondrial fragment rows. Repeated rows remain separate observations. The exact mitochondrial labels are `chrM` and `M`. `frac_mito` divides mitochondrial rows by all rows. `frac_dup` is one minus the total number of rows divided by summed read multiplicity. A zero multiplicity total in 2.4.0 produces a nonfinite duplicate fraction and a warning.

Only GTF/GFF records with feature type `transcript` supply TSS positions. The forward coordinate is transcript start minus one, the reverse coordinate transcript end minus one. Identical promoters with the same strand collapse. Each nonmitochondrial insertion contributes to the overlapping transcript windows extending 2,000 bases per side. Forward windows clip their left edge at chromosome coordinate zero. Minus-strand offsets use the right edge as specified in the original. For each barcode, `tsse` is the maximum moving mean over the 4,001-position profile, divided by the mean over the two outer 100-base regions plus 0.1. The moving mean uses up to eleven positions and divides by the number available at each boundary. Both releases accept a GFF3 transcript with only an ID attribute for this computation. [Legacy QC source](https://github.com/scverse/SnapATAC2/blob/d58c7b637ed9e7b2f6e2c9b193ca1e6db960a72a/snapatac2-core/src/qc.rs) · [2.4.0 QC source](https://github.com/scverse/SnapATAC2/blob/7154268673e8a50046b67af4fbf2512953a3a42f/snapatac2-core/src/preprocessing/qc.rs)

The study presets are 1,000 fragments and TSSe 10 for P043 (2.4.0), and 1,500 fragments and TSSe 2 for P099 (1.99.99.3). Both minima are inclusive. The default `--qc-rule both-pass` requires both minima. To examine the alternative interpretation of the P099 exclusion wording, `--qc-rule either-pass` retains a barcode meeting either minimum and records a warning. The original Python import functions default to 200 fragments and TSSe 1. Supply those two values explicitly to apply the original import defaults.

`results/fragment-sizes.tsv.gz` counts paired input rows of each observed interval length for each barcode. It includes mitochondrial rows and barcodes that fail QC. This diagnostic comes directly from the input intervals. The historical original tile matrices store insertion counts and lose the pairing needed to recover these lengths.

## Sparse tile matrix

Set `--bin-size N` to generate a Matrix Market file with retained barcodes on rows and genomic tiles on columns. Each tile sums the insertion counts at its covered bases. The original engines store per-cell base insertion depth as an unsigned byte. A base with 256 insertions therefore contributes zero to its tile, and 258 contributes two. QC still counts all contributing fragments. The Java operation writes a warning when this occurs.

The 2.4.0 tile defaults exclude the literal chromosome names `chrM,M,chrY,Y`. Legacy keeps all supplied reference chromosomes. An explicit `--exclude-chroms 'chrM,M,chrUn*'` replaces the default with those exact names, as in the P043 script. The asterisk is literal. Custom exclusions on the legacy output project its tile matrix to the listed complement.

| Result | Contents |
| --- | --- |
| `tiles.mtx.gz` | Integer cell-by-tile counts with one-based Matrix Market indices. Absent coordinates carry zero. |
| `tile-barcodes.tsv` | Names in matrix row order. |
| `tile-chromosomes.tsv` | Complete column axis, one row per included chromosome, ordered by name. Each row records length, one-based first column, tile count and bin size. |
| `run.json` | Selected edition, thresholds, processed and retained barcode counts, warnings and output digests. |

For column offset `i` within a chromosome, starting at zero, the interval is `[i × bin_size, min((i + 1) × bin_size, length_bp))`. Chromosome names must match across files. If a fragment's insertion falls outside the supplied reference axis, it has no tile. Records with matching annotation can still contribute to QC. A run retaining zero barcodes writes its QC table and an unreportable status. Check `WARNINGS.md` and confirm the assembly, transcript annotation and thresholds before retrying.

## Verification

The public PBMC comparison uses 118,807 fragment rows from 180 barcodes in the first 30 Mb of chromosome 1. With regional thresholds of 500 fragments and TSSe 5, 177 barcodes pass. For each release, the test checks every QC value, keep flag, barcode, tile label and matrix entry against the original executable. It also checks all 50,275 barcode-by-length groups directly against the input intervals. Separate original-release controls exercise near-origin transcripts on both strands, duplicate transcript features, partial final bins, mitochondrial and Y chromosome handling, unsigned-byte overflow and 2.4.0 single-end records. A duplicated-input sorting control forces the native spill path. [Complete comparison receipt](NATIVE-COMPARISON.json)

To rerun, use `tools/literature/snapatac2/native_qualify.py` with the packaged JAR, the prepared original controls directory, the parent directory of both original Python installations, a new scratch path and a report path. The script writes only aggregate technical checks to the report. Per-barcode tables and reference matrices stay in the supplied analysis directory. [Qualification program](../../../tools/literature/snapatac2/native_qualify.py) · [Original comparison program](../../../tools/literature/snapatac2/native_compare.py)
