# Numbat genomic interval concordance

`numbat compare-calls` measures concordance between two sets of copy-number segments from one specimen. Each input is a tab-separated file with `CHROM`, `seg_start` and `seg_end`. The endpoints are inclusive. Supply the same genome assembly and chromosome names on both sides. The default masks the 30 intervals in Numbat 1.4.2’s GRCh38 gap table. Use `--gaps FILE` for a different assembly or callable mask expressed as excluded ranges (`CHROM,start,end`). Use `--gaps none` for an unmasked comparison.

```sh
omicsmatic numbat compare-calls --truth dna-segments.tsv --calls rna-segments.tsv \
  --state nonneutral --out paired-comparison
```

By default, every input row participates regardless of the state column. Pass `--state nonneutral` to exclude `neu` or a state such as `--state amp` to select that exact annotation from both files. Check that both assays use the same vocabulary. The implementation masks gaps, takes the union of overlapping intervals within each input and counts covered bases. Precision divides the intersection by called bases, recall divides it by truth bases, and Jaccard divides it by the union. Empty denominators produce `NaN`. The output gives all three metrics overall and by chromosome. The overall counts apply to the supplied covered ranges. Pool multiple specimens by summing counts through separate comparisons. [Original Numbat 1.4.2 interval functions](https://github.com/kharchenkolab/numbat/blob/fcb2bbcba74ce96e0c8a0ab7efc24996846ee700/R/utils.R)

## Five paired myeloma samples

Gao et al. evaluated 22 tumor samples and benchmarked five myeloma specimens with matched flow-sorted whole-genome sequencing. Their archived analysis contains chromosome-resolved WGS and four RNA-caller tracks for each of these five specimens. Its code references intermediate RNA and DNA segment tables in the authors’ analysis directories. The archive includes plotted tracks and selected exact genomic coordinates. [Original study](https://doi.org/10.1038/s41587-022-01468-y) · [Frozen analysis notebook](https://github.com/kharchenkolab/NumbatAnalysis/blob/bf181ad60fd6e7e10e1b0cf9041ac43be9864c41/notebooks/benchmark_bulk.ipynb)

| Comparison | Result |
| --- | --- |
| Published WGS and Numbat tracks, 22 autosomes in each of five specimens | Pooled figure-derived precision 0.9957, recall 0.9589, Jaccard 0.9549. Figure resolution varied from 0.922 to 0.936 Mb per pixel. |
| Exact printed chromosome 3 WGS segments | All five source rows recovered. The first gain boundary read from the figure was 115,712 bp from the printed genomic coordinate. A printed 113 kb neutral segment is shorter than one pixel. |
| Archived pooled calculations | Two stored executions of the same displayed R expression give precision 0.992 and 0.983. Both report recall 0.954. The full-precision intermediate tables needed to resolve the precision difference were unavailable from the released analysis repository. |
| Original five-donor genomic-landscape supplement | Matched nine chromosome-consistent marker loci across five specimens. Of 19 locus/specimen entries with independently reported WGS, exome sequencing or FISH support, 10 had the same gain/loss direction at the marker midpoint in the published WGS track and eight in the Numbat track. |

The marker comparison asks a different question from whole-genome overlap. A curated clinical marker can represent an arm-level event, focal changes can fall below the figure resolution, and the original molecular assays differ in coverage. The marker labeled CAP1 on chromosome 14 was excluded because its human gene annotation maps to chromosome 1. The cells with no listed orthogonal assay do not contribute to the 19 positive observations. [Original genomic landscape, Supplementary Data 1](https://doi.org/10.1038/s41467-021-22804-x) · [Figure and table checks](REVIEW-PUBLISHED.json)

## Independent single-cell DNA check

The method authors also published five clone-level biallelic-deletion probabilities at the same NCI-N87 chromosome 7 segment, with a maximum probability of 0.2603. An independent study deposited 100 kb scDNA bins for this human gastric cancer cell line. Loss was the most common cellular copy-number category in all 535 overlapping bins, with an absolute majority in 530. The observed fraction of cells with loss ranged from 0.475 to 0.958. The original RNA and DNA results agree on the location and direction under a permissive RNA call. Requiring RNA posterior probability above 0.5 leaves no call. The deposited scDNA gain/base/loss categories cannot establish whether both copies were deleted. [NCI-N87 source notebook](https://github.com/kharchenkolab/NumbatAnalysis/blob/bf181ad60fd6e7e10e1b0cf9041ac43be9864c41/notebooks/NCI-N87.ipynb) · [Independent published DNA reference](https://zenodo.org/records/20260649)

Across 50 profiles, the packaged command agreed with the original Numbat 1.4.2 `evaluate_calls` and `compare_segs` functions and direct GenomicRanges counting. All 1,804 integer fields and 223 undefined rate fields matched. The largest difference across 1,130 finite rates was 5.0 × 10⁻¹⁶. These comparisons include five exact source chromosome 3 DNA rows, the published alternative DNA consensus definitions, all five RNA/WGS tracks with state-specific and pooled comparisons, and the independent measured NCI-N87 DNA bins. Separate replays on the warning-aware build and the final roundoff-aware release each reproduced all 100 scientific tables byte-for-byte. [Warning-aware replay](REVIEW-FINAL.json) · [Final release](REVIEW-RELEASE.json) · [Packaged results](REVIEW-COMPARISON.json) · [Reference restoration](REVIEW-REFERENCES.json) · [Scientific retention](REVIEW-RETENTION.json)
