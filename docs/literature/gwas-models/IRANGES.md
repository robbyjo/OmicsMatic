# IRanges coordinate windows and overlaps

Use `iranges` to resize intervals, construct strand-aware promoter windows or return overlap pairs, counts and matching query rows. Java works with plain or genomic ranges. The three corresponding `-original` commands call Bioconductor in a local R installation. See [comparison results and hashes](IRANGES-RESULTS.json).

## Before interpreting results

| Signal | What to do |
| --- | --- |
| **SKIP3 · exit 3** | Restore the named file or supply the required R executable and package library. If installation is prohibited, leave that analysis skipped. Both missing input and missing R were tested. |
| **FAIL2 · exit 2** | Check tab-separated headers, coordinate bounds, reversed endpoints and arguments. Correct the error and use a fresh output directory. A range with start 12 and end 10 failed as expected. |
| **Completed with warnings · exit 0** | Read `WARNINGS.md` and `analysis-status.json`. Review all dropped rows and zero-hit counts. In particular, verify assembly, coordinate origin, strand and chromosome names before interpreting an absence. |

Use one assembly for both inputs. Genomic coordinates are **1-based and inclusive**. Use the header below and tab separators. The plain integer form uses only `id`, `start` and `end`. Supply either form consistently across a comparison. A strand of `*` matches either orientation. Chromosome labels are case-sensitive and must agree literally. Use row indices to distinguish repeated IDs.

```tsv
id	seqnames	start	end	strand
peak	chr12	85279786	85280928	*
```

For a conventional 0-based, half-open BED row [s,e), import start s + 1 and end e. A closed single-base range has equal endpoints. An empty range has end equal to start minus one. The adapter accepts integer bounds within the representable R range. It does not perform assembly conversion. Use Java 17 or later and a fresh output location for each run.

```sh
JAR=build/cli/omicsmatic-0.4.1.jar
java -jar "$JAR" iranges resize --input dyads.tsv --width 160 --fix center --out resized
java -jar "$JAR" iranges promoters --input anchors.tsv --upstream 500 --downstream 500 \
  --seqlengths sizes.tsv --out windows
java -jar "$JAR" iranges overlaps --query peaks.tsv --subject variants.tsv --out matches
```

`resize` and `promoters` emit `ranges.tsv`. In the centered case, the new start is the old start plus floor((old width − new width) / 2). Promoter windows use the start on the plus strand and end on the minus strand. The optional chromosome table has columns `seqnames` and `length`. If supplied, it drops whole windows crossing a sequence boundary. Inspect `hits.tsv` for pair identities and overlap widths, `counts.tsv` for every query including those with no hits and `subset.tsv` for matching queries in original order.

## P013 · Mouse mm9 dyad windows

The [Nature methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/) describe 160-base fragments, 500-base flanks for heat maps and 200-base flanks for density profiles. No IRanges version was specified. For the latter two uses, the [authors’ plotting code](https://git.ecdf.ed.ac.uk/soufi_lab/motif_mononucleosome/-/blob/aeae5e96a14879395d69f8cc87053a2cba62c823/motifs_on_nucs.R) passes **both BED fields literally** to IRanges. A row with endpoints 1,000 and 1,001 thus creates an intermediate two-base closed range on the plus strand. Equal 500-base promoter flanks give 500–1,499. Applying the conventional BED conversion instead shifts both window endpoints one base right.

The eight calls retained **673,596 of 673,597 windows**. Java, the original adapter, the released coordinate statements under two R versions and independent arithmetic produced identical coordinate tables, preserving source row order and duplicates. Six heat-map raster headers and the two printed profile axes also matched expected dimensions. The authors’ private chromosome file was unavailable. We matched [UCSC mm9 sizes](https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/mm9.chrom.sizes) by chromosome name. At source line 123, input row 147,872, the window exceeded chr12 by 287 bases. Each route dropped it.

**The 160-base placement is an assumption.** A centered resize of the conventionally imported one-base intervals covered all 504,242 distinct positions. Every position occurred in the 14,561,317-row public baseline. The released code does not resolve which adjacent placement the authors used for an even width. These checks address window geometry only. They do not assess the signal inside a window.

## P094 · Human hg38 facial atlas

The [Nature Genetics methods](https://doi.org/10.1038/s41588-026-02748-y) jointly credit IRanges and GenomicRanges for `findOverlaps()` and `subsetByOverlaps()`. We used [Tables 2 and 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/41588_2026_2748_MOESM4_ESM.xlsx) and the [authors’ link-table code](https://github.com/AlekErickson/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/table/Links_Table_code.html). In the code, seven calls to `findOverlaps()` identify pairs for subsequent table joins. The 50,289 distinct Table 2 peak coordinates were treated as closed intervals. Table 7 supplied 59,247 CAGE rows. After excluding 34 without chromosome labels and collapsing 41 duplicate adjusted intervals, 59,172 remained. The comparison preserves `chr23` and `chrX` as distinct.

| Subject | Hit pairs | Matched peaks | Distinct matched subjects |
| --- | ---: | ---: | ---: |
| CAGE, 100 bases added at each end | 12,944 | 8,762 | 12,702 |
| CAGE, original endpoints | 11,974 | 8,363 | 11,869 |
| SNP positions | 871 | 570 | 871 |
| H3K27ac | 6,883 | 6,874 | 5,422 |
| Stage 17 chromatin | 100,039 | 50,229 | 85,959 |

Java and the original R adapter matched all **132,711 hit rows**, **251,445 count rows** and **74,798 subset rows** against independently indexed integer endpoints. Adjusted CAGE coordinates recovered all 12,944 deposited pairs. Omitting the extension lost 970. The article reports 12,699 distinct regions, three fewer than the workbook calculation. The SNP, H3K27ac and stage 17 comparisons use the annotations recoverable from Table 2. The full preselection tracks and original assembly conversions were unavailable. Three other calls in the authors’ link-table code concern coarse and granular differentially accessible regions and VISTA enhancers. Their Table 2 fields contain cluster labels or element IDs. Recover the corresponding original coordinate tables before testing those three calls.

**Review rs12810608.** Table 2 places it at chr12 position 85,280,929, one base beyond the peak ending at 85,280,928. Both implementations return no overlap for that pair. Table 2 annotates 571 peaks with 872 SNP positions, while the article reports 572 and 874. Keep the disagreement visible. Do not alter coordinates to force a match.

### How much do labels and endpoints matter?

The [sensitivity test](../../../tools/literature/gwas_models/iranges_sensitivity.py) repeats the adjusted CAGE calculation under two hypothetical input changes. These are separate controls. The table above retains the authors’ literal coordinates and labels. An independent sweep of sorted endpoints reproduced the baseline and both alternatives. Java and the original R command matched every pair, row identity and width in each alternative.

| Change made in isolation | Pairs | Difference from the deposited overlap table |
| --- | ---: | --- |
| Rename all 1,873 CAGE subjects labeled `chr23` to `chrX` | 13,076 | 132 additional pairs, 98 additional matched peaks |
| Add one to each linked peak start, keeping its end fixed | 12,941 | 3 lost pairs and 2,720 changed widths among the shared pairs |

## Reproduce the comparisons

Use Linux, Python 3.11 or newer and a JDK on `PATH`. The study replay uses the pinned [IRanges 2.40.0 library installer](../../../tools/literature/iranges/install_runtime.py) and [source version lock](../../../tools/literature/iranges/runtime-lock.json). It needs R 4.4.2 and package build dependencies, including development headers for OpenSSL and libcurl. If a CRAN source moved, obtain its exact archive with the locked SHA-256 and use the installer's `--source-cache` option. The P013 second direct comparison used R 4.6.2 with IRanges 2.46.0 and GenomicRanges 1.64.0. That comparison uses the second interpreter directly.

Set `R442` and `RCURRENT` to the corresponding absolute paths to `Rscript`. Set `LIB` to a new private library location under an existing parent, and `CURRENT_LIB` to the second interpreter’s Bioconductor library. Skip the installation step if the pinned library is already available. From the checkout root, set `JAR` as above. Save the Table 2/7 workbook linked above as `p094.xlsx` and use new output directories throughout.

```sh
T=tools/literature
python3 "$T/iranges/install_runtime.py" --r "$(dirname "$R442")/R" --out "$LIB"
python3 "$T/iranges_p013_sources.py" --out authors
python3 "$T/iranges_p013_prepare.py" --authors authors --out prepared-windows
python3 "$T/iranges_p013_figures.py" --authors authors --out plots
python3 -B "$T/iranges_p094_prepare.py" --workbook p094.xlsx --out prepared-peaks
```

The source replay executes the coordinate statements from the deposited plotting script. Verify its exact revision and inspect it before use. The script reads the mm9 chromosome sizes by name. The following checksum guard stops the replay if the checked source changes.

```sh
set -e
echo "baba9e27d1bc06d0e4699ee0251e1aa4e750256fc2e540d0ac01841142aa0b6b  authors/motifs_on_nucs.R" | sha256sum -c -
R_LIBS_USER="$LIB" "$R442" --vanilla "$T/iranges_p013_original.R" \
  authors prepared-windows historical 2.40.0 1.58.0
R_LIBS_USER="$CURRENT_LIB" "$RCURRENT" --vanilla "$T/iranges_p013_original.R" \
  authors prepared-windows second 2.46.0 1.64.0
python3 -B "$T/gwas_models/iranges_check.py" --jar "$JAR" \
  --jar-sha256 "$(sha256sum "$JAR" | cut -d' ' -f1)" \
  --rscript "$R442" --r-library "$LIB" --historical historical --current second \
  --windows prepared-windows --plots plots --peaks prepared-peaks --out check
python3 -B "$T/gwas_models/iranges_sensitivity.py" --jar "$JAR" \
  --jar-sha256 "$(sha256sum "$JAR" | cut -d' ' -f1)" --peaks prepared-peaks \
  --rscript "$R442" --r-library "$LIB" --out sensitivity
```

Review `sensitivity/sensitivity.json`, `check/comparison.json`, the eight source cases plus the centered resize in `check/windows`, the five sets of overlap tables under each provider and the four cases in `check/diagnostics`. The [checker](../../../tools/literature/gwas_models/iranges_check.py) compares ordered records and SHA-256 values. To run an individual original operation, append `-original` to the operation name in the first examples and pass `--rscript "$R442" --r-library "$LIB" --runtime-version 2.40.0`. Keep raw outputs private when using personal data.
