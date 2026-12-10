# Building an SME interaction mask

Use `omicsmatic sme mask` to turn functional annotations and LD blocks into a mask that both `sme fit` and `sme fit-original` can read. Pick the focal SNPs you want to test. Keep all background variants in the original BIM.

```text
omicsmatic sme mask --bim cohort.bim --include-bed functional.bed --ld-blocks ld.bed --variants focal-ids.txt --out prepared-mask
```

Use `prepared-mask/mask.h5` with the **same BIM row order** in each fit. The manifest records the SHA-256 of the BIM and each supplied annotation. A reordered BIM changes the meaning of every index. The caller supplies the genome assembly and chromosome labels used by both files.

| Input | Interpretation |
| --- | --- |
| `--include-bed` | Include variants whose one-based BIM position falls within a zero-based, half-open BED interval. Overlapping annotations form a union. Chromosome names must match exactly. |
| `--include-variants` | An alternative to BED annotations. Supply one unique BIM variant ID per line. Both formats produce the same inclusion set when they select the same markers. |
| `--ld-blocks` | Exclude every BIM marker in the focal marker's LD block. Blocks on each chromosome must be disjoint. Adjacent blocks may share an endpoint. |
| `--variants` | Restrict output to the listed focal IDs. The compiler writes them in BIM order. Omitting this option writes one set of datasets for every locus, which can make the output large. |

With only LD blocks, all BIM markers are initially eligible. With only functional annotations, each focal marker excludes itself. Combining both sources first selects the functional set and then removes the focal block. The output records zero-based BIM row indices. Each focal dataset under `gxg` (when present) contains the eligible set before exclusion. Each `ld` dataset contains the focal block or the focal row alone. The study also used trait-specific partner sets. Supply the annotations for the intended trait and analysis. [P242 methods](https://doi.org/10.1016/j.ajhg.2025.07.004)

**Check the counts before fitting.** The last column of `focal-counts.tsv` gives the surviving partners for each focal marker. If a focal SNP falls outside every supplied block, the compiler excludes only that SNP and writes a warning naming the number of affected markers. Check the assembly, chromosome labels and block coverage. If any focal has zero surviving partners or the supplied blocks overlap, the command exits with code 2 and writes `WARNINGS.md`. Correct the inputs and rerun into a new directory.
