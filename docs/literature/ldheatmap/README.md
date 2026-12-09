# Pairwise linkage disequilibrium heatmaps

OmicsMatic can plot a reported regional linkage disequilibrium (LD) matrix and estimate LD from individual-level diploid genotypes. The Taiwan Biobank study used LDheatmap to visualize pairwise r² near candidate variants. Its released matrices provide direct examples of the plotting operation. [Paper and released data](PAPERS.md)

| Command | Input | Main output |
| --- | --- | --- |
| `ldheatmap plot` | Labeled square r² or absolute D′ matrix | Upper-triangle values, pair table and SVG heatmap |
| `ldheatmap genotypes` | Sample-by-marker 0/1/2 hard calls | Pairwise r² or absolute D′ estimates and SVG heatmap |
| `ldheatmap original` | Either input and a configured LDheatmap 1.0-6 R library | Original PDF heatmap, return matrix and actual per-cell colors |

```sh
omicsmatic ldheatmap plot --matrix regional-r2.csv --positions positions.tsv \
    --measure r2 --flip true --colors high-to-low.txt --out regional-plot
omicsmatic ldheatmap genotypes --genotypes hard-calls.tsv --positions positions.tsv \
    --measure r2 --out genotype-plot
```

A matrix must identify the same markers in the same order on both axes. Supply the measure already present in that matrix. For hard calls, the first column identifies the sample and each subsequent marker column holds 0, 1, 2 or a missing value. The optional position table has columns `marker` and `position` in input order. Supply physical coordinates in bases to show the actual regional span. Distinct variants can share a position. Palette files list one hex color per line from the highest LD value to the lowest. [Native commands and supported inputs](NATIVE.md) · [Original runtime and prerequisites](ORIGINAL.md)

**Check warnings before interpreting a heatmap.** Missing or out-of-range upper-triangle values can produce uncolored cells. With genotype input, check which markers had two observed alleles, the number of jointly observed genotypes, and differences between the original bounded likelihood optimizer and a direct likelihood evaluation. The independent checks describe how these differences propagate into D′ for a rare allele. A status file and recovery instructions identify missing dependencies or failed analyses in the output directory. [Independent likelihood checks](LIKELIHOOD.md) · [Study validation scope](PAPERS.md)
