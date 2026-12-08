# IBIS for phase-free detection of shared genomic segments

IBIS detects long segments that two people inherited from a common ancestor using unphased diploid genotypes. The Java detector supports IBD1 (one shared haplotype), IBD2 (two shared haplotypes) and within-person homozygosity by descent (HBD). The original runtime adapter uses the study's IBIS 1.20.9 release. [IBIS methods](https://pubmed.ncbi.nlm.nih.gov/32197076/) · [Versioned source](https://github.com/williamslab/ibis/tree/664c53088181dd4b5b1b246a9ab69456d42b202c)

**Original IBIS warning for cohorts above 32 people.** On the verified Linux build, IBIS 1.20.9 misread genotypes at particular sample positions and produced artificial chromosome-wide segments. Among 99 CEU and 99 FIN participants, it called 595 such IBD2 segments per population. Those calls disappeared when every pair was evaluated in panels of at most 32. In an independent 36-person Armenian panel, the same test removed six chromosome-wide IBD2 calls and preserved the four IBD1 calls. Use `ibis detect` or run the supplied script to evaluate all pairs with the original binary in smaller groups. The adapter records this warning whenever a FAM has at least 33 participants. [Sample-order controls](NATIVE-ORDER-CONTROL.json) · [Independent 36-person panel](ORIGINAL-LARGE-PANEL.json) · [Small-panel procedure](../../../tools/literature/ibis/native_tiled_original.py)

| Command | Use |
|---|---|
| `ibis detect` | Call segments in Java from a SNP-major PLINK BED/BIM/FAM cohort with genetic positions. |
| `ibis original` | Run the version-checked upstream executable and retain its original result files. |
| `ibis add-map` | Insert genetic positions into PLINK marker metadata using a matching reference map. |
| `ibis map-length` | Calculate the summed genetic span of the mapped chromosomes. |
| `ibis coefficients` | Estimate kinship, IBD2 fraction and degree of relationship from text or binary IBIS segments. |
| `ibis evaluate` | Measure segment precision and recall by length bin, with optional FAM-based sample matching. |

```sh
omicsmatic ibis detect --bfile cohort --ibd2 true --hbd true --out native-calls
omicsmatic ibis original --bfile cohort --ibd2 true --hbd true \
  --executable /path/to/ibis --out original-calls
omicsmatic ibis evaluate --truth reference.seg --calls native-calls/segments.tsv \
  --fam cohort.fam --out overlap
```

**Study use.** Ringbauer and colleagues used IBIS on high-coverage genotypes to identify candidate reference segments for visual inspection. They also evaluated its precision and recall after downsampling ancient DNA sequencing coverage. The released workbook contains 4,000 IBIS values across 50 replicates, four segment-length bins and ten technology/coverage conditions. The plotted points were checked against the workbook. For six additional study-data comparisons the Java and original detectors agreed on all reported fields. The exact historical command lines and the full original benchmark genotype inputs were unavailable. [Study and specific comparisons](PAPERS.md) · [Paper](https://doi.org/10.1038/s41588-023-01582-w)

**When a run skips or fails**, read the terminal message and warning file in the output directory. Exit 3 reports missing inputs or an unavailable original runtime. Supply the matching PLINK trio, map, or IBIS 1.20.9 executable named in the message. Exit 2 reports malformed data, unsupported options or a failed run. When two nonempty segment files have zero common pairs, check whether one uses IID and the other FID:IID. `ibis evaluate --fam cohort.fam` resolves both conventions and reports ambiguous IDs. [Native detector](NATIVE.md) · [Original setup](ORIGINAL.md) · [Maps, kinship and scoring](UTILITIES.md)
