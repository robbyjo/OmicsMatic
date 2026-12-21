# Count paired structural variants by genomic region

`delly p042-tiles` converts curated tumor breakpoints into a table of recurrence counts and three SVG maps. It follows the [Figure 3 analysis](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_3/structural_variation_and_copy_number_variation_landscape.R#L114-L149) from [Kim et al., Nature](https://doi.org/10.1038/s41586-025-09812-3). This step runs entirely in Java. See [P042 source and access limits](PAPERS.md) for the upstream DELLY calls.

**Read the counts as directional recurrence.** The same tumor can contribute twice to a pair of different regions. Use `unique_tumors` for the number of distinct tumors. A count of two does not establish that two tumors are involved.

## Start from events

Use one row per curated event after sample selection and quality review. Supply one-based [GRCh38 coordinates](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes) with chromosome names chr1 through chr22, chrX and chrY. The first and second endpoints must remain in the supplied order. Use the same identifier across repeated measurements of a tumor. Resolve reciprocal VCF breakend records before using this command. Duplicating an event in reverse order can change the result.

Save this tab-separated example as `events.tsv`. The five named columns are required. Extra columns such as CLASS and CT are allowed. Tumor identifiers are literal and case-sensitive. Blank, dot and NA identifiers fail.

```tsv
tumor_id	CHROM1	POS1	CHROM2	POS2
T1	chr8	35000001	chr11	65000001
T1	chr8	35000012	chr11	65000018
T1	chr11	65000003	chr8	35000002
T2	chr8	35000003	chr11	65000015
T2	chr17	35000004	chr17	35000120
T3	chr8	40000000	chr11	65000002
```

```sh
java -jar omicsmatic.jar delly p042-tiles --input events.tsv --out event-map
```

The chr8/chr11 pair has four input events, two tumors and a directional count of three. T1 contributes once in each direction. T2 also contributes once to the chr17 diagonal. The last record appears in `excluded.tsv`.

## Read a published table

Use `--counts` with this exact header in `published.tsv`. Provide each pair at most once, in upper-triangle order using numeric chromosome order followed by X and Y, then ascending position within a chromosome. Only complete 5 Mb intervals and the final clipped intervals are valid. Counts must be nonnegative integers up to 2,147,483,647.

```tsv
CHROM1	START1	END1	CHROM2	START2	END2	n
chr3	85000001	90000000	chr4	70000001	75000000	0
chr19	20000001	25000000	chr19	20000001	25000000	107
```

```sh
java -jar omicsmatic.jar delly p042-tiles --counts published.tsv --out published-map
```

Here one pair has an explicit zero and one has a count of 107. All other pairs are unknown. This mode preserves supplied rows, including zeros, and leaves missing cells gray. Aggregate counts cannot recover tumor IDs or orientations.

## Counting rules and outputs

1. Construct 631 regions in steps of 5,000,000 bases starting at position 1 on each chromosome. Clip the last interval to the chromosome length. The script uses **start ≤ position < end** even though the genome ranges have inclusive endpoints. This leaves each exact end unassigned. For instance, 5,000,000 is excluded and 5,000,001 enters the next region. Check input record numbers and both endpoint flags in `excluded.tsv`. No coordinates are shifted.
2. For two different regions, count distinct tumors in each direction separately. Sum these two counts for `n`. On the diagonal both directional tests give the same set and the script averages them. In event mode, `orientation.tsv` gives the two counts, distinct tumors, tumors observed in both directions off the diagonal and total contributing input rows. This file contains positive pairs only.
3. Read `df_sv_tiles.tsv` for the full upper triangle of 199,396 pairs in event mode, or only the supplied pairs in counts mode. Only the table includes sex chromosomes. No tumor identifiers are written to the result tables.
4. View `autosomes.svg`, `chr8-chr11.svg` and `chr17-chr20.svg`. Zoom in for exact counts in the cell titles. Color saturates at 20. The two detailed views mark the [script's intervals](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_3/structural_variation_and_copy_number_variation_landscape.R#L284-L320). These are original layouts with a fixed color scale for comparison across datasets. The CNA panels are separate analyses.

**Check the exit code and `analysis-status.json`.** At exit 0, review `WARNINGS.md` if present for excluded endpoints, both orientations, no positive pairs or missing data. Use `manifest.yaml` to check the input SHA-256, row counts and grid. For **SKIP3**, restore the missing file. For **FAIL2**, check identifiers, coordinate assembly, interval ends, count format and repeated pairs. Retry in a fresh directory. Never interpret partial output.

## Reproduce the comparisons

For validation only, use Python 3.11 or later, R with dplyr and internet access. The tested versions were R 4.6.1 and dplyr 1.2.1. Run from the project root with a new output directory.

```sh
python tools/literature/delly/verify_tiles.py --jar omicsmatic.jar --rscript Rscript --out comparisons
```

Inspect `comparison.json`. The verifier checks pinned inputs, table rows, orientation counts, excluded positions and the cells and counts in all 15 maps. It checks the authors’ three R expressions directly for 1,911 region pairs. The complete grid comparison uses an independent Python calculation.

* The [published fragments](https://github.com/RyulKim-Inocras/breast_cancer/tree/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data) contain ten events and ten cohort pairs. The two sets do not overlap. Five cohort counts are positive, with a maximum of 107. The full 1,364-tumor cohort calls were unavailable.
* [SEQC2 Table S4](https://pmc.ncbi.nlm.nih.gov/articles/PMC9746098/) provides 1,788 consensus events from a single human cancer cell line. These occupy 629 pairs. In 53 off-diagonal pairs the same cell line contributes in both directions. This comparison tests the counting convention, independent of the original caller.
* A constructed boundary test covers all 631 region ends. A separate simulated workload uses 208,540 events and 1,364 identifiers to exercise the scale of the study. Neither is evidence of biological recurrence.
