# Native classic GERMLINE 1.5.3

`germline-ibd call` finds pairs sharing long phased segments on one chromosome. Use ordered, biallelic SNPs in a four-column PLINK MAP and a PED whose first and second alleles retain their respective haplotype phase across loci. Supply unique family/individual pairs, unique marker IDs and complete single-character alleles. The Java reader accepts plain input or gzip files with a `.gz` suffix.

```sh
omicsmatic germline-ibd call --ped cohort.ped --map chr3.map \
    --extension genotype --min-length 3 --bits 128 --err-hom 1 --err-het 0 \
    --out chr3-classic-genotype
```

Choose a fresh output directory. Each match appears in `segments.match` and the headered `segments.tsv`. These tables give the ordered family and individual IDs, chromosome, endpoints in bp and marker IDs, marker count, length, unit, mismatch count and two homozygosity flags. Row order can differ between engines.

## Segment calling

By default, the caller divides the chromosome into 128-marker slices. An exactly matching haplotype slice seeds a pair of individuals. Extension proceeds in both directions across successive eligible slices. In default haplotype mode, any one of the four haplotype pairings must differ at no more than `--err-hom` sites (default 1). The pairing can change between slices. In genotype mode a slice can also pass when its number of opposing homozygotes is at most `--err-het` (default 0). With `--haploid true`, homologues become separate units with .0 and .1 suffixes. The caller then compares those specific haplotypes using the `--err-hom` threshold. [Version 1.5.3 manual](https://gusevlab.org/projects/germline/usage.html) · [Original method](https://doi.org/10.1101/gr.081398.108)

The final slice can extend a seed, including when the final slice is complete. It cannot initiate a match. The upstream end scan uses the shortest matching prefix across the four haplotype pairings in diploid haplotype mode, the corresponding haplotype prefix in haploid mode, or the prefix without opposing homozygotes in genotype mode. A completely matching final slice contributes at most its width minus one. An upstream marker count can include padding if that slice is incomplete. The Java caller retains the count and bounds the physical position, marker ID and length at the final real marker.

## Interpreting results

The third MAP field holds cumulative cM. Nonpositive entries take the nearest originally positive coordinate strictly within 100,000 bp. A tie uses the right-hand coordinate. When either endpoint still lacks a map value, the numeric length threshold (default 3) is applied in physical megabases, and the reported unit is `MB`. Inspect units before pooling results.

The mismatch count sums opposing homozygotes in the matched seed-eligible slices. The two homozygosity flags describe the last such slice. For each individual the heterozygous-marker count must be at most the sum of the two error allowances. Use per-marker genotypes to assess homozygosity over a whole interval.

**Missing inputs produce SKIP3.** Restore the named PED or MAP and retry in a fresh output directory. **Invalid inputs or options produce FAIL2.** Check phased alleles, marker count and ordering, map columns and extension mode. An empty run produces a warning. Check seed size, phasing, map units and minimum length before interpreting it. [Original runtime and comparisons](ORIGINAL.md) · [Study use and available evidence](PAPERS.md)
