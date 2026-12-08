# Strand merging and regional methylation

P174 used MethylDackel 0.5.2 to extract cytosine counts from deduplicated human blood alignments. Its workflow also ran the original positional methylation-bias diagnostics. The article describes regional methylation rates from calls passing a coverage threshold. The release does not specify how the authors averaged those calls. The Java commands below operate on six-column MethylDackel bedGraphs. [P174](https://doi.org/10.1016/j.ajhg.2025.12.004) · [Pinned study workflow](https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/tree/bf4280b304215de76843e9d646c92d1e1fa6d106) · [Original merge algorithm](https://github.com/dpryan79/MethylDackel/blob/8d1a77e2200807e4f8306fd89f70b2367d5789f1/mergeContext.c)

## Combine strand counts

```sh
java -jar omicsmatic-0.4.1.jar methyldackel merge-context \
  --reference GRCh38.fa --calls sample_CpG.bedGraph.gz --out sample-merged
```

Supply a coordinate-sorted bedGraph containing one-base cytosine observations. The six columns are chromosome, zero-based start, exclusive end, integer methylation percentage, methylated count and unmethylated count. Supply the exact FASTA plus its `.fai`. A BGZF FASTA also requires its `.gzi`. The native command reads either strand from the original reference, matches the source's adjacent-CpG preference, and recognizes CHG across an intervening ambiguous reference base. A CpG receives a two-base interval and a CHG receives a three-base interval. A single observed strand still represents the full context interval. CHH calls retain their original positions.

The counts for both strands are added before the percentage is calculated. The stored percentage truncates `100 × methylated / (methylated + unmethylated)` to an integer. Original 0.5.2 keeps one pending CpG and one pending CHG. The command writes the same row order, including cases where a CHH is emitted before an earlier symmetric context. When a mixed-context `merged.bedGraph` breaks coordinate order, sort by chromosome and numeric start before using an indexer.

## Calculate rates for genomic regions

```sh
java -jar omicsmatic-0.4.1.jar methyldackel regions \
  --calls sample_CpG.bedGraph.gz --regions signature.bed --min-depth 31 --out sample-regions
```

Each BED row produces one row of `regions.tsv`, in the supplied order. Zero-based half-open coordinates apply to both files. A call contributes once to every region whose interval it overlaps. Overlapping and identical regions can therefore contain the same calls. Thresholds apply to the count on each input row. A merged CpG row uses the combined depth across strands. For a strand-specific threshold, supply the original one-base calls. The default minimum depth is one. A minimum of 31 implements a strict threshold above 30×.

| Column | Calculation |
|---|---|
| `overlapping_calls`, `eligible_calls` | All overlapping rows, and those meeting the minimum depth |
| `methylated`, `unmethylated`, `depth` | Sums of eligible methylated and unmethylated counts, and their total |
| `pooled_fraction` | Total methylated counts divided by total depth |
| `mean_site_fraction` | Arithmetic mean of the individual count-derived fractions |
| `mean_reported_percent` | Arithmetic mean of the percentages in bedGraph column 4, on the 0–100 scale |

Regions with zero eligible depth retain their counts and have `NA` for all three rates. The regional summaries are explicit analysis choices for the available count data. See the public study validation for the coverage and limitations of the P174 comparison.

## Warnings and recovery

Read `WARNINGS.md` along with `analysis-status.json`. A missing FASTA, required index, count table or interval table produces exit 3. Restore the file and use a fresh output directory. Invalid single-cytosine widths, unknown reference contigs, a reference base outside C/G, a count outside the upstream 32-bit range, zero depth or unsorted merge input produce exit 2. Fix assembly or format before rerunning. Source percentages inconsistent with the input counts produce a warning. The regions command exposes what the reported percentages and counts each imply.

In an upstream 0.5.2 control, one valid human CpG followed by an unknown contig produced one result row and an error on stderr, but the executable returned zero. The native command and original adapter reject this input and withhold the partial bedGraph. Check that every input contig occurs in the FASTA index. [Direct control](NATIVE-SOURCES.json)

## Comparison using measured human WGBS

Across two BWA-meth human WGBS inputs, 103,708 distinct single-cytosine calls were submitted separately by context and again as a combined file. The eight native merged bedGraphs reproduced every byte of 205,980 original MethylDackel data rows. A separate comparison against the original alignment-based `extract --mergeContext` command reproduced all 102,990 CpG, CHG and CHH data rows across six context-specific files. The two operations supply different track description headers. [Integrated extraction comparison](NATIVE-INTEGRATED.json)

Both mixed-context files had genomic positions emitted out of order and the native command warned in each case. [Eight original comparisons](NATIVE-COMPARISON.json) · [Human alignment provenance](../bwa-meth/ORIGINAL.md)

BEDTools 2.31.1 supplied independent interval overlaps for both single-cytosine and merged inputs. At minimum depths 1, 3 and 31, twelve profiles covered 156 intervals. The native output matched the reference counts for all of them, including 94 intervals with zero eligible depth. All 186 defined rate cells agreed to 2.23 × 10⁻¹⁶. The original and merged counts, interval definitions and verified regional results are retained on the authorized results host. [Rate comparisons](NATIVE-COMPARISON.json) · [Verified private archive](NATIVE-RETENTION.json)
