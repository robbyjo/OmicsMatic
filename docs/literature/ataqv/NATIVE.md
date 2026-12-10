# ataqv 1.0.0 BAM and peak metrics in Java

`ataqv metrics` reads alignment-level QC metrics from a BAM. For the P187 donor-by-cell-type analysis, supply a pseudobulk BAM and peaks called for the corresponding cell type. Use the assembly and chromosome names of that BAM for peaks, exclusions and transcription start sites. OmicsMatic reads gzip-compressed and plain BED files.

```sh
java -jar omicsmatic-0.4.1.jar ataqv metrics \
  --organism human --bam donor-celltype.bam \
  --ignore-read-groups --name donor-celltype \
  --peaks celltype.broadPeak --exclude blacklist.bed.gz \
  --out donor-celltype-qc
```

The default human autosomes are 1–22 and chr1–chr22. Other built-in choices are mouse, rat, fly, worm and yeast. A custom `--autosomal-reference-file` replaces all default names. The mitochondrial default is the single literal `chrM`. Set `--mitochondrial-reference-name MT` for an MT-named assembly. Peak and TSS exclusions remove an entire BED feature on any bases of overlap. Other reads on that chromosome remain eligible. Supply BED intervals with nonnegative starts and positive lengths. The fourth BED column supplies peak names. Each strand-specific TSS needs its strand in column six.

## Read grouping and count definitions

By default each RG tag yields a separate metrics row. Without header read groups the default name is the complete BAM basename, including its extension. `--name` overrides that default. `--ignore-read-groups` pools all records. A previously undeclared tag creates a group and a warning. Empty header groups are omitted. If a header declares groups but an untagged record has no available fallback group, the command exits with a recovery message. Pool the records or repair their RG assignments to run that input.

- Counts follow the 1.0.0 order of decisions. All alignment records contribute to total reads, flag counts and MAPQ. A QC failure takes priority over unpaired, read-unmapped and mate-unmapped states. RF, FF and RR orientation diagnoses take priority over MAPQ zero and the properly paired count.
- HQAA counts individual high-quality autosomal alignments. Each must survive the preceding diagnoses, be properly paired, mapped, primary, nonduplicate and have MAPQ at least 30. Both mates can count. The length is the absolute signed template length. The short interval is 50–100 bp, and the mononucleosomal interval is 150–200 bp, both inclusive.
- Peak overlap uses the alignment span from CIGAR, including reference-consuming deletions and skips. Multiple peaks can count the same HQAA. `hqaa_in_peaks` is the sum of assignments, `frip` divides that sum by HQAA, and `hqaa_overlapping_peaks_percent` multiplies the fraction by 100. With overlapping peaks the fraction can exceed one. `ppm_in_peaks` counts each eligible properly paired autosomal alignment once regardless of how many peaks it hits.
- The original 1.0.0 binary search considers a peak ending exactly at the read start as a candidate. On that non-overlap, the release ends its candidate scan and may miss a later overlapping peak. Its comparison also depends on the sort order of nested peaks. Java preserves these behaviors. Territory sums the widths of retained peaks, including overlap between peaks.
- The 1.0.0 MAPQ median uses inclusive boundaries for adjacent rank bins. Observations exactly at a bin boundary can produce a different value from the usual median. The TSV reports the release value. Reads beyond the maximum observed primary proper-pair length determine the too-distant diagnosis among otherwise undiagnosed improper same-reference pairs.

## Outputs

| File | Contents |
| --- | --- |
| `metrics.tsv` | One row per nonempty group, with read diagnoses, MAPQ, fragment ratio, peak totals, duplicate fractions and FRiP. Optional `tss_enrichment` holds the 1.0.0 BAM-wide score for each group. |
| `fragment-lengths.tsv` | Group, fragment length, count and fraction of all reads. The release exports all bins 0–1,000 including zero counts. Longer templates still contribute to HQAA and maximum fragment length. |
| `mapq.tsv` | Group, observed MAPQ and count, including filtered and unmapped records. |
| `peaks.tsv` | Group, chromosome, start, end, name, overlapping HQAA and territory of each retained input peak. |

Undefined ratios are written as `NA`. The extra `frip` column is also `NA` when no peaks file was supplied. The source-compatible peak count and percentage columns retain the original no-peak conventions. Use the CLI warnings for absent HQAA, unknown groups or empty filtered peaks.

Four public human BAM configurations and a 27-record flag and interval control matched ataqv 1.0.0 across 288 scalar comparisons and 403,328 ordered distribution values. The pooled human sample yielded 115 peak assignments among 400 HQAA (28.75%). The two read groups yielded 11.5% and 46.0%. [Native comparison](NATIVE-COMPARISON.json)

The native implementation was independently written against the GPL-3.0-or-later ataqv 1.0.0 behavior. The complete original metrics JSON and interactive report are available through the original adapter. [Parker Lab ataqv 1.0.0](https://github.com/ParkerLab/ataqv/tree/0c9571f6fd50cb31482c90e407e6f0b95843b028) · [Read and fragment definitions](https://github.com/ParkerLab/ataqv/blob/0c9571f6fd50cb31482c90e407e6f0b95843b028/src/cpp/Metrics.cpp) · [Peak assignment](https://github.com/ParkerLab/ataqv/blob/0c9571f6fd50cb31482c90e407e6f0b95843b028/src/cpp/Peaks.cpp)
