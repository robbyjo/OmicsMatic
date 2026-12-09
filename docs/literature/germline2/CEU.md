# Human chromosome 22 and phase-switch controls

This check uses 20,115 phased SNPs in 99 CEU individuals from the 1000 Genomes Phase 3 chromosome 22 release. The panel contains biallelic sites also present with the same alleles in the GRCh37 HapMap3 release. The project reference record identifies the precise VCF generation and genetic map. [Reference provenance and checksums](../ibd-tools/REFERENCE-GCS.json) · [1000 Genomes Phase 3](https://www.internationalgenome.org/category/phase-3/)

## Unmodified phased data

The inputs contain 314 complete 64-marker words and 19 trailing markers. For every pair, the independent implementation compares allele strings at every complete word. In haplotype mode the same two haplotypes must match throughout the word. In individual mode any one of the four possible haplotype pairings can match, and the pairing can change between words. Within one individual, only the two different haplotypes are compared.

The check derives the endpoint positions, interpolated genetic length, number of words and gap field. It verifies each length to the six significant digits printed by the tagged C++ program. These counts include source self-segments where applicable. They describe allele-sharing calls. The true descent relationship of each natural interval is unknown. [GERMLINE2 v1.0 source](https://github.com/gusevlab/germline2/tree/502d2bde29a0f747ecee86d667cfa24c423043a1)

| Output mode | Allowed missing words | Segments ≥1 cM | Segments ≥4 cM | Segments ≥8 cM | Segments ≥12 cM |
| --- | ---: | ---: | ---: | ---: | ---: |
| Individual | 0 | 1,573 | 15 | 4 | 2 |
| Individual | 1 | 3,936 | 23 | 3 | 3 |
| Haplotype | 0 | 1,577 | 13 | 4 | 2 |
| Haplotype | 1 | 2,329 | 17 | 4 | 4 |

With one gap allowed, the original writes an unsigned, underflowed gap count at the chromosome end for three individual-mode calls and two haplotype-mode calls. The comparison retains the raw value. The 19 trailing markers do not form a complete seed word.

## Known copied tract

The positive control copies the first haplotype of NA06984 into the first haplotype of a copy of NA06985 over 6,720 SNPs. The GRCh37 interval spans chr22:29,174,770–40,905,072, or 33.478051–50.178618 cM. The backgrounds of the donor, target and two additional samples come from the same public panel. Only the control input contains this introduced tract.

Two variants of the control exchange the target’s two phase labels every 64 or 32 markers within the tract. This changes phase labels at 1,144 or 1,103 heterozygous sites, respectively, while preserving every diploid genotype from the positive control. The check measures how much of the **known 16.70 cM tract** is covered by the focal pair’s calls. Overlapping calls contribute their shared interval only once.

| Switch spacing | Individual, 0 gaps | Individual, 1 gap | Haplotype, 0 gaps | Haplotype, 1 gap |
| --- | ---: | ---: | ---: | ---: |
| No switches | 100% | 100% | 100% | 100% |
| Every 64 markers | 100% | 100% | 0% | 100% |
| Every 32 markers | 0% | 0% | 0% | 0% |

The table uses a minimum call length of 8 cM. These are deliberately placed switches on one tract. Population sensitivity and ancient-sample switch rates require separate evidence. Results at thresholds of 1, 4, 8 and 12 cM are retained for every setting. [Numerical verification](CEU-COMPARISON.json) · [Ancient study evidence](PAPERS.md)

## Reproduce

Run these commands on a host with access to the reference generations, Java and the original v1.0 Linux executable. Each analysis needs a fresh output directory.

```sh
scripts=tools/literature/germline2
python3 -B "$scripts/ceu_sources.py" docs/literature/ibd-tools/REFERENCE-GCS.json refs
python3 -B "$scripts/ceu_panel.py" refs panels
python3 -B "$scripts/ceu_qualify.py" --jar omicsmatic-0.4.1.jar --g2 /path/to/g2 \
    --panels panels --stage ceu-validation --out ceu-comparison.json
```
