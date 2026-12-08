# Calling unphased human IBD segments in Java

`ibis detect` scans SNP-major PLINK BED/BIM/FAM data for shared genomic segments without haplotype phasing. The default profile detects IBD1, including pairs sharing both homologs. Enable `--ibd2 true` to identify IBD2 and `--hbd true` to detect individual homozygous-by-descent tracts. [IBIS 1.20.9 source](https://github.com/williamslab/ibis/tree/664c53088181dd4b5b1b246a9ab69456d42b202c) · [Method paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7118564/)

```shell
omicsmatic ibis detect --bfile population --ibd2 true --hbd true --out calls
```

`segments.tsv` gives the two IIDs, chromosome, first and last marker positions in bp, IBD type, first and last positions and length in cM, callable marker count, error count and error density. HBD calls use one IID in `hbd.tsv`. Use `--family-ids true` for FID:IID keys if different families share an IID. Rows from different chromosomes can appear in a different order than in original IBIS. Validation compares every column and preserves row multiplicities.

| Setting | IBD1 | IBD2 | HBD |
|---|---:|---:|---:|
| Minimum callable markers | 436 | 186 | 186 |
| Minimum genetic length (cM) | 7 | 2 | 3 |
| Maximum running error rate | 0.004 | 0.008 | 0.008 |

Marker thresholds are inclusive. Length must exceed the threshold. IBD1 flanks adjacent to a confirmed IBD2 call retain the original boundary and error rules. The original can report an error count of −1 on the left IBD1 flank. Preserve this sentinel in downstream summaries. `--max-gap-cm` caps intermarker distances when testing segment length. Output coordinates and lengths use the original map. P078 reports screening above 4 cM in its high-coverage analysis. [Study settings and results](PAPERS.md)

The detector packs each person's two homozygous states and missing genotypes into 64-marker windows that restart at chromosome boundaries. IBD1 counts opposing homozygotes. IBD2 counts discordant unmasked genotypes. HBD counts heterozygous sites. A window with limited errors can extend a candidate. A subsequent error-free window commits those errors and establishes the segment endpoint. Missing sites affect error density and callable-marker thresholds. The final partial window retains the source’s bit-padding behavior, including its effect on HBD. [Released detector](https://github.com/williamslab/ibis/blob/664c53088181dd4b5b1b246a9ab69456d42b202c/IBIS.cc)

**Check the map.** The genotype reader omits nonpositive physical coordinates and requires ordered markers. If the first two retained genetic coordinates are zero it assumes a 1 cM/Mb map and rejects later nonzero genetic coordinates. Supply a consistent map. If any analyzed chromosome ends below 6 map units, IBIS multiplies all genetic coordinates by 100. Give `--no-convert true` for short intervals already in cM. `WARNINGS.txt` explains empty call sets, map changes and input or execution failures. [Pinned genotype reader](https://github.com/williamslab/genetio/blob/4bd7e1570478df3e8fd53e03c535bfdefc3b6507/marker.cc)

## Warning for original IBIS 1.20.9 on panels above 32 people

The C++ transpose shifts a 64-bit value by 64 or more bits when reading FAM slots 33–64 in each group of 64. C++ leaves these shifts undefined. On the qualified Linux build, 99-person CEU and FIN runs each yielded 595 apparent whole-chromosome IBD2 calls among 35 people. These pairs disagree at 39,131–47,195 measured genotypes in CEU and 38,563–46,627 in FIN. None of the calls survived pair-complete original reanalysis in panels of at most 32. In each population a measured pair had no calls alone, in slots 1–2, or in slots 32–33. The same genotypes in slots 33–34 produced whole-chromosome IBD1 or IBD2, depending on the analysis settings. The erroneous results can differ across compilers and architectures. [Original input-order controls](NATIVE-ORDER-CONTROL.json)

`ibis detect` reads the BED genotypes directly. To compare it with unmodified IBIS, use the Python/NumPy utility below. It divides FAM order into groups of at most 16, tests every within-group and between-group pair on unions of at most 32, and emits each pair's calls once. HBD uses each individual's own group. The output records source warnings, the number of assigned pairs and the number of original calls. The program removes its temporary subsets. [Original executable workflow for large panels](../../../tools/literature/ibis/native_tiled_original.py)

```shell
python tools/literature/ibis/native_tiled_original.py \
  --bfile population --ibis /path/to/ibis --ibd2 --hbd --out original-checked
```

The CEU and FIN comparisons each tested 4,851 pairs with 28 original calls per profile. They covered default thresholds, IBD2/HBD, relaxed length and marker thresholds, and capped genetic gaps on the mapped portion of chromosome 22. A separate 23-person Armenian array tested 22 autosomes, zero-coordinate markers and genuine IBD2 segments. P078 uses distinct ancient samples. [Full numerical comparisons](NATIVE-COMPARISON.json) · [Diagnostic outcomes](NATIVE-DIAGNOSTICS.json) · [Generation-specific reference restoration](NATIVE-REFERENCES.json) · [Private retention](NATIVE-RETENTION.json)

The release JAR matched 8,594 IBD1, 61 IBD2 and 72 HBD output rows across 13 profiles (104,652 original fields). The 23-person Armenian sensitivity run yielded 49 IBD2 segments and 15 left flanks with negative error counts. Eight missing, invalid, warning and output-protection controls passed. Both qualified JARs produced identical scientific tables. Every final table was checked against the retained private archive of 132 scientific files. [Final package replay](NATIVE-REPLAY.json) [Full comparison](NATIVE-COMPARISON.json) · [Input-order control](NATIVE-ORDER-CONTROL.json)
