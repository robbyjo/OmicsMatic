# Native EHdn cohort and interval analyses

## Compare a cohort

```sh
omicsmatic expansionhunter-denovo case-control-locus --multisample-profile cohort.multisample_profile.json --manifest cohort.tsv --out loci
omicsmatic expansionhunter-denovo case-control-motif --multisample-profile cohort.multisample_profile.json --manifest cohort.tsv --out motifs
omicsmatic expansionhunter-denovo outlier-locus --multisample-profile cohort.multisample_profile.json --manifest cohort.tsv --out outliers
```

Use the multisample JSON produced by the original release. A manifest row contains the sample ID, `case` or `control`, and the source profile path, separated by whitespace. The cohort analysis reads counts and sequencing depths from the combined JSON. Manifest order supplies the resampling order. An unobserved count for a manifest sample contributes zero. A profile-only sample can affect the magnitude filter. The command warns when the manifest and profile sample sets differ. Use the original study's grouping and coverage protocol when interpreting results.

Locus operations analyze reads inside a repeat whose mates anchor them to a genomic interval. Motif operations analyze pairs of in-repeat reads. Each observed count is multiplied by 40 and divided by the sample's depth. Case-control testing retains features with at least one normalized count of 5 or greater by default. Set `--min-inrepeat-reads` for loci and `--min-inrepeat-read-pairs` for motifs. Locus operations accept `--target-regions` in BED format. The source distance calculation includes intervals touching at either endpoint. [EHdn depth and count processing](https://github.com/Illumina/ExpansionHunterDenovo/blob/v0.9.0/scripts/core/common.py) · [Region arithmetic](https://github.com/Illumina/ExpansionHunterDenovo/blob/v0.9.0/scripts/core/regiontools.py)

The default case-control analysis uses average ranks for ties and the one-sided normal approximation for higher case counts, with the variance formula in release 0.9.0. Alternatively `--test-params permute_10000` draws case ranks from the pooled ranks **with replacement**, counts sums at least as large as observed, and adds one to the numerator and denominator. The correction multiplies each P value by the count of tested features after the magnitude and region filters. An eligible entry called `unaligned` contributes to that denominator even though the locus results omit its row. The original target-region filter cannot parse an unaligned entry. [Rank-sum and resampling code](https://github.com/Illumina/ExpansionHunterDenovo/blob/v0.9.0/scripts/core/wilcoxontest.py) · [Case-control locus workflow](https://github.com/Illumina/ExpansionHunterDenovo/blob/v0.9.0/scripts/casecontrol/locusworkflow.py)

For `outlier-locus` and `outlier-motif`, the program resamples the whole cohort 100 times with replacement. It takes the 95th percentile of each resample, fits the mean and population standard deviation of those percentiles, and floors the standard deviation at 1. A result row requires a case with a score above 1. The native commands use the authors' seed of 42 and the NumPy legacy sampling convention. `results.tsv` uses the original header and field order, including the two-decimal output of the outlier scripts. `summary.tsv` records the number of features inspected, tested and emitted. An uncomputed or missing biological effect cannot be inferred from an empty results file. [Original outlier code](https://github.com/Illumina/ExpansionHunterDenovo/blob/v0.9.0/scripts/outlier/locusworkflow.py)

## Intersect discovery results with family intervals

```sh
omicsmatic expansionhunter-denovo intersect-ibd --candidates loci/results.tsv --segments family-segments.bed --out candidate-family
```

Candidates require `chrom` or `contig`, `start`, `end` and `motif`. The fourth BED field supplies the family label. This operation uses half-open intervals and reports strictly positive overlap lengths. It retains the input candidate columns and each matching family row in source order, including repeated coordinates. A shared family segment helps localize a candidate. The intersection does not change its P value. [Ataxia study](https://doi.org/10.1016/j.ajhg.2023.11.008)

## Compare discovery calls with assembled alleles

```sh
omicsmatic expansionhunter-denovo match-loci --loci sample.locus.tsv --truth assembly-expansions.bed \
  --confidence assembly-confident-regions.bed --window 600 --out matched
```

Supply the EHdn locus table and an **already eligible** truth BED with contig, 0-based start, exclusive end, motif and optional unique ID. A zero-length BED interval can represent a sequence inserted relative to the reference. The Broad comparison retains assembly expansions whose classification contains INS and motif size is at most 50. Keep the assembly, reference and cohort consistent. Omit `--confidence` only when a confidence-mask filter is outside the intended analysis.

The benchmark excludes EHdn contigs starting with `chrUn_` or ending in `_random`, `_alt`, `chrM` or `chrY`. With a confidence BED, it first tests each call's widened half-open interval against that mask. For matching, the authors store an EHdn call from start through end inclusive and query it with the truth interval from `start0 + 1 - window` to `end0 + window`, upper endpoint excluded. Motif comparison considers cyclic rotations on both strands and preserves repeat-unit length. All eligible pairs appear in `matches.tsv`. `calls.tsv` and `truth.tsv` retain the respective denominators, including unmatched entries. Excluded calls remain identifiable in the call table. A discovery outside the compared truth set requires independent assessment. [Broad human STR benchmark comparison](https://github.com/broadinstitute/str-truth-set/blob/972275cc5eb30c897806b022c412ea880ec11ce2/tool_comparison/scripts/intersect_expansion_hunter_denovo_results_with_truth_set.py)

**Warnings and recovery.** Review terminal output, `WARNINGS.md` and `analysis-status.json`. The original merger can emit `Counts: null` when every profile lacks repeat evidence. The tagged Python statistics then fail to read the table. Native analysis skips this case with exit 3 and produces no P values. An empty JSON object is accepted and yields a header-only result with a warning. Exit 3 also identifies a missing prerequisite. Restore the named file or executable. Exit 2 identifies invalid inputs or a runtime error. Check the reported data, contig convention, group assignment or configuration and use a fresh output directory on retry.
