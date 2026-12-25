# Build a sparse genetic relationship matrix in Java

`saige-tools --engine native` reads a typed SAIGE sparse-GRM recipe and an autosomal PLINK BED panel. It needs no external installation. The default engine remains the [original Linux adapter](omics-2023-2026/SAIGE_WORKFLOWS.md). For null-model fitting and association tests use an admitted original runtime. **If that runtime is missing or installation is prohibited, skip those steps.**

## Choose the pair screen

| Goal | Flag | What it computes |
| --- | --- | --- |
| Compare with SAIGE 1.5.2 | `--pair-screen sampled` (native default) | Screen on a fixed random marker set and refine candidates on every retained marker |
| Obtain the full threshold graph for this panel | `--pair-screen all` | Evaluate every off-diagonal pair on every retained marker and export `pairs.tsv` |

**A sampled matrix can miss relatives above the cutoff.** In the upstream synthetic panel the full calculation found 5,671 qualifying pairs. The 100-marker screen kept 4,122 and missed 1,549. These counts describe that panel only. The pinned [1.5.2 source](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/src/SAIGE_fitGLMM_fast.cpp#L1783-L1854) passes one fewer than the number of pairs as an exclusive loop endpoint. Sampled mode preserves that behavior and reports the two omitted sample rows, even when all eligible markers are drawn. All-pairs mode removes both sources of omission. It is an independent extension.

1. Copy the [example recipe](../../examples/saige/sparse-grm.json) to a private directory. Set `genotypes` to the BED prefix without its extension, relative to the recipe or absolute. Supply matching BIM and FAM files, unique IIDs and variant IDs, chromosome numbers 1–22 and the actual assembly. Verify ancestry, genotype coding, marker QC and LD pruning before use.
2. Choose `min_maf`, `max_missing`, `relatedness_cutoff` and `random_markers`. The schema requires a positive draw count, observed diagonals and seed 1. Exhaustive mode ignores the draw count. Keep the two workflows in separate new output directories.
3. Set resource limits for the panel, including `max_matrix_entries` for all stored pairs **and** the diagonal. The panel uses approximately one byte per four genotype cells plus marker metadata, lookup tables and JVM overhead. `memory_chunk_gib` limits concurrent result rows, with at least one row. It does not bound the whole heap. Exhaustive work grows with the number of markers times the square of the sample count. Check resources on a smaller panel first.

```sh
java -jar omicsmatic.jar saige-tools --engine native --recipe cohort.json --out screened
java -jar omicsmatic.jar saige-tools --engine native --recipe cohort.json --pair-screen all --out complete
```

**Check `WARNINGS.md` and `analysis-status.json`.** Exit 3 means restore the missing recipe or PLINK file. Exit 2 means correct the reported input, resource or audit failure. Retry with a new directory. Never use quarantined partial files. Keep the sample IDs, genotype snapshots and results private.

## Interpret the result

- `grm.mtx` stores the lower triangle in symmetric Matrix Market format. The one-based indices follow `sample-ids.txt` in FAM order. Retain the observed diagonal, including zero values. Review any zeros before fitting. Sparsity does not guarantee positive definiteness.
- `markers.tsv` records each BIM row, A1 frequency after imputation, observed missing count, QC decision, imputed A1 count, screen eligibility and one-based draw order. Zero in the draw column means undrawn. Missing calls receive the nearest integer observed mean dosage, rounding halves up. An all-missing row fails admission.
- The refinement set uses the post-imputation frequency and observed missingness in single precision. The R sampling pool applies a second frequency check in double precision. With zero minimum MAF, retained constant rows contribute zero to the full sum and remain in its denominator. Review the pool and actual draws, especially for a singleton pool where R treats a single index as an upper bound.
- Each retained marker contributes the product of two A1 counts centered at twice the allele frequency and standardized by the square root of twice the frequency times its complement. Both screening and refinement include equality at the single-precision cutoff. Inspect `native-audit.json` for that cutoff, counts and checksums. Recheck borderline pairs with the requested version. BLAS summation order can affect screening near the threshold.
- The matrix and sample roster use the typed GRM bundle format. Review the [original sparse-matrix numerical findings](omics-2023-2026/SAIGE_NUMERICAL_FINDINGS.md) before using a sparse model for association tests.

## Select unrelated participants

Only all-pairs mode exports the complete set of retained off-diagonal pairs. Use the same roster and additive-GRM scale. Provide a TSV headed `sample_id` and `eligible`, with one row per IID in the intended order. Recompute true/false eligibility from the phenotype and required covariates for each analysis. Supply the actual generation cutoff from the audit. It must be no higher than the selection threshold.

For example, if the generation cutoff was 0.0625, use the following command to select at 2<sup>−3.5</sup>. Input order is an explicit choice for equal degrees. The result is maximal under the stated graph and tie rule. Inspect `decisions.tsv` before using it.

```sh
java -jar omicsmatic.jar unrelated-select --samples eligibility.tsv --pairs complete/pairs.tsv --cutoff 0.08838834764831845 --pair-generation-cutoff 0.0625 --pair-coverage complete-above-cutoff --scale additive-grm --ties input-order --out unrelated
```

## Study evidence and verification

| Study | What the authors used |
| --- | --- |
| [P191](https://doi.org/10.1016/j.ajhg.2026.05.014) | SAIGE 1.3.6 ancestry-specific sparse GRMs with 5,000 random markers, cutoff 0.125, minimum MAF 0.05 and maximum missingness 0.05 |
| [P194](https://doi.org/10.1016/j.ajhg.2026.05.013) | Per-phenotype unrelated sets using a SAIGE relatedness matrix and a strict threshold of 2<sup>−3.5</sup> |
| [P204](https://doi.org/10.1016/j.ajhg.2025.09.012) | A sparse GRM for lipid-trait analysis with SAIGE 1.3.0 |
| [P220](https://doi.org/10.1016/j.ajhg.2025.08.013) | A pruned array panel, 5,000 random markers and cutoff 0.05. The separate 2,000-marker step concerned variance ratios |

The [comparison record](saige-sparse-grm/RESULTS.json) uses synthetic examples from [the pinned SAIGE source](https://github.com/saigegit/SAIGE/tree/365deeff9149fc2b5a66da8fa3799637bcb30af3). No study cohort was rerun. All 5,122 stored values and coordinates and all 1,000 IDs matched a saved original 1.5.2 run exactly. An independent R implementation checked all 500,500 possible lower-triangle coordinates and both screens. Two further checks used 96 synthetic samples and 6,000 distinct markers with added missing calls. Both used 5,000 draws, minimum MAF 0.05 and maximum missingness 0.05 as test choices. The sampled and exhaustive pair counts were 248 and 248 at cutoff 0.125, and 283 and 284 at cutoff 0.05. Across the controls, the maximum coefficient difference from double-precision R was below 0.000010. On the lower-cutoff graph, Java and independent Python selection retained the same 32 of 82 eligible individuals in the same visit order.

To rerun the checks, supply Python 3.11 or newer, base R, and the verified upstream `extdata/input` directory. Use an unused output path. Supply `--original` with a saved original 1.5.2 bundle containing `grm.mtx` and `sample-ids.txt` for the 1,000-sample `_22chr_random1000` example, 100 draws, cutoff 0.125 and both QC limits 0.05. Omitting it skips the original executable comparison. Neither checker installs dependencies.

```sh
python tools/literature/saige_grm/compare.py --inputs PATH_TO_EXTDATA_INPUT --jar build/cli/omicsmatic-0.4.1.jar --original ORIGINAL_GRM_DIRECTORY --out checked
```
