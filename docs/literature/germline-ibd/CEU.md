# Classic GERMLINE on a known human haplotype tract

A copied chromosome 22 tract tests whether GERMLINE 1.5.3 can bridge known genotype disagreements. The four sample backgrounds and 20,115 phased markers come from the public 1000 Genomes CEU array panel. We copied the first haplotype of NA06984 into the corresponding haplotype of a copy of NA06985 at 6,720 markers between 29,174,770 and 40,905,072 bp (GRCh37). The genetic span is 16.700567 cM. The other two people retain their published genotypes. [Reference generations and checksums](../ibd-tools/REFERENCE-GCS.json)

The middle of this tract contains 28 consecutive 128-marker slices spanning 9.943426 cM. At selected sites where the donor is homozygous, we changed the target’s copied allele. In the heterozygous control the target still carries a donor allele on the other chromosome. In the opposing-homozygote controls neither target allele matches the donor. The input generator counts the alleles and mismatches separately in every slice. There are 56 edited sites in each two-change control, 280 in the ten-change control and 308 in the eleven-change control.

## Tract recovery

The table gives the percentage of the known tract covered by the union of donor–target calls at least 8 cM long. Each run admitted calls of 1 cM or longer. The two numbers in each heading are the original `-err_hom` and `-err_het` options in that order.

| Changes per internal slice | Haplotype 1/0 | Haplotype 2/0 | Haplotype 10/0 | Genotype 0/0 | Genotype 0/2 | Genotype 0/10 | Genotype 10/10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| None | 99.88% | 100% | 100% | 100% | 100% | 100% | 100% |
| Two target heterozygotes | 0% | 100% | 100% | 100% | 100% | 100% | 100% |
| Two opposing homozygotes | 0% | 100% | 100% | 0% | 100% | 100% | 100% |
| Ten opposing homozygotes | 0% | 0% | 100% | 0% | 0% | 100% | 100% |
| Eleven opposing homozygotes | 0% | 0% | 0% | 0% | 0% | 0% | 0% |

In the ten-change panel, genotype extension with both tolerances set to ten recovered the full copied tract. Its qualifying donor–target calls also extended 3.394 cM outside the copied interval. The descent history outside the interval is unknown. Both the recovered length and the extra called length matter when selecting a tolerance. A zero at the 8 cM threshold can coexist with shorter calls. Results at 1, 4, 8 and 12 cM, including exact-haplotype settings, are in the [comparison record](CEU-COMPARISON.json).

The verifier reads both PED genotypes for every reported pair. It checks the marker IDs, coordinate endpoints, marker count, map distance, opposing-homozygote count over matched slices, and the two homozygosity flags on the last matched slice. It compares complete 15-field output multisets across callers and retains the hashes for each raw output. The paper’s four-person Afanasievo benchmark used separate inputs. [Study methods and scope](PAPERS.md) · [Author release](https://gusevlab.org/projects/germline/)

## Reproduce

Restore both public reference objects using their exact GCS generations. Use absolute paths to the tested JAR and the original Linux executable, and fresh directories for panels and outputs.

```sh
python3 -B tools/literature/germline2/ceu_sources.py \
    docs/literature/ibd-tools/REFERENCE-GCS.json refs
python3 -B tools/literature/germline-ibd/ceu_discordance.py refs panels
python3 -B tools/literature/germline-ibd/ceu_classic_validate.py \
    --panels panels --germline /path/to/germline --jar /path/to/omicsmatic.jar \
    --output comparisons --report comparisons.json
```
