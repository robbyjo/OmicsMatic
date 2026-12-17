# duoNovo classification of human parent–child variants

[R032, Boukas and colleagues](https://doi.org/10.1016/j.ajhg.2026.02.006) classified candidate variants from a phased proband and one parent. This native Java command implements the long-read classification step of [duoNovo 0.1.0](https://github.com/sbergercnmc/duonovo/tree/c10f6e540d2db85c3a72247c2c722e052b6f6c55). Use it for research with independent verification of parental origin. A de novo label describes the haplotype pattern and does not establish pathogenicity.

## Run

```sh
java -jar omicsmatic.jar duonovo classify --vcf duo.vcf.gz --proband Child --out calls
```

Use an existing joint long-read VCF with two distinct samples in either order. Specify the child's exact sample ID. Supply tab-separated, grouped, coordinate-sorted records, complete diploid genotypes, one to four literal alternate alleles, and nonoverlapping reference spans. Use GT, DP, GQ and PS in FORMAT, with integer depth, genotype quality and phase identifiers. A missing PS can be a dot. A missing PS cannot define the ends of a block but a row inside a block can still supply evidence. All rows enter the analysis regardless of FILTER. Apply any intended site filters before running.

| Option | Default | Meaning |
| --- | --- | --- |
| `--depth`, `--gq` | 20, 30 | Both samples must meet both minima. |
| `--width`, `--boundary` | 10000, 2000 | The shared block's inclusive width must exceed the first value. Candidates must overlap the block after trimming both ends by the second value. |
| `--ibd`, `--non-ibd` | 0, 40 | Maximum mismatches for a match and strict lower bound for dissimilarity. The first must be smaller. |
| `--test` | `alt` | Test alternate allele 1 against parental 0/0. Select `both` to include the reference allele against parental 1/1. |
| `--targets` | all | Optional BED of candidate intervals. Sites outside remain available as evidence. |
| `--exclude` | none | Optional BED of problematic regions. Overlaps become failed QC after classification and multiple-call counting. |

BED uses zero-based starts and exclusive ends. Use matching chromosome names throughout. Set width at least twice the boundary. For a targeted comparison, supply the intervals and thresholds explicitly. The verifier's sensitivity settings are illustrative.

## Read the outputs

`candidates.tsv` reports one-based inclusive coordinates, sample GT, depth, genotype quality, shared block, tested allele and side, class, QC reason, two Hamming distances, three supporting genotype counts and the count of same-side de novo calls. `summary.tsv` includes zero counts for absent classes. Check `analysis-status.json` and warnings before interpreting either file.

The classifier intersects proband and parent phase-set spans after quality filtering. For each side, it leaves out same-side candidates and compares both proband haplotypes with both parental haplotypes across the shared block. A unique match and a sufficiently dissimilar opposite haplotype give `de_novo` on the matching side or `on_other_parent_haplotype` on the opposite side. Ambiguous matches give `uncertain`, with the better and worse of the two minimum distances. Multiple qualifying same-side de novo candidates in a block receive `on_multi_denovo_haplotype`. Inspect `QC_fail_step` for `failed_QC`.

**Genotype conventions matter.** The [original selection code](https://github.com/sbergercnmc/duonovo/blob/c10f6e540d2db85c3a72247c2c722e052b6f6c55/R/duoNovo.R#L165-L183) requires a phased 1|0 or 0|1 proband and a slash-separated homozygous parental genotype. For example, parental 0|0 contributes to comparisons but does not qualify as 0/0 for candidate selection. Unphased heterozygotes can count as support while unresolved comparisons contribute no mismatches. Check warnings for unresolved haplotypes or no eligible candidates.

**Quality-control edge case.** When no record fails both depth and GQ, the [original R indexing](https://github.com/sbergercnmc/duonovo/blob/c10f6e540d2db85c3a72247c2c722e052b6f6c55/R/duoNovo.R#L111-L139) can leave a low-depth candidate in the classification set. In a separate synthetic check, R labeled the depth-19 site at 1,125,511 and its passing neighbor at 1,125,101 as a multiple-call pair. Java enforces the paper's minimum depth of 20. It records `failed_QC` with `low_depth` for the first site and `de_novo` for the second. The same strict rule applies to GQ. The verifier asserts the two observed differences separately.

**SKIP3** means a required local file is missing. Restore it before retrying. **FAIL2** means a validation or calculation failed. Check sample IDs, field completeness, sorting, phase-set overlaps, BED names and cutoffs, then use a fresh output directory. This scope excludes phasing, short-read concordance, VCF rewriting, downstream clinical annotation and the paper's trio performance evaluation.

## Compare with the original R implementation

The Java command has no R dependency. For the independent comparison, download the four unmodified files under [R](https://github.com/sbergercnmc/duonovo/tree/c10f6e540d2db85c3a72247c2c722e052b6f6c55/R) into `source/R`, retaining LF endings. The [verifier](duonovo/verify.py) checks their SHA-256 digests. It runs the original `duoNovo` on a synthetic 1,222-record family VCF in default, reference-inclusive and targeted modes. It compares 17 fields across 52 candidate results and checks all five class totals, a missing file and an invalid threshold.

```sh
python -I -B docs/literature/duonovo/verify.py --source source --rscript /path/to/Rscript \
  --java /path/to/java --jar omicsmatic.jar --out comparison.json
```

The comparison used R 4.6.1, Bioconductor 3.23 with VariantAnnotation 1.58.0 and GenomicRanges 1.64.0, plus matrixStats 1.6.0. The Windows generics and matrixStats binaries reported builds under R 4.6.2. The verifier also accepts a local package library at `source/Rlib`. It uses no participant records.
