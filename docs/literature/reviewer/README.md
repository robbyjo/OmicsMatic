# REViewer 0.2.7

REViewer uses ExpansionHunter graph alignments and genotype calls to draw read pileups on proposed haplotypes. The SCA4 study used version 0.2.7 to inspect the ZFHX3 repeat. OmicsMatic provides the original renderer and three native Java commands for quantifying read evidence and analyst concordance. [SCA4 paper](https://doi.org/10.1016/j.ajhg.2023.11.008) · [REViewer methods](https://doi.org/10.1186/s13073-022-01085-z) · [Tagged source](https://github.com/Illumina/REViewer/tree/v0.2.7)

## Generate a pileup

```sh
java -jar omicsmatic.jar reviewer original --reads sorted.realign.bam --vcf sample.vcf \
  --reference genome.fa --catalog loci.json --locus ZFHX3 --out original-run
```

Use the sorted, indexed graph BAMlet, single-sample VCF, exact locus definition and indexed reference used for genotyping. Supply the graph flank length used by ExpansionHunter. The pinned renderer produces the original SVG, phasing scores and allele depths. [Runtime and setup](ORIGINAL.md)

## Inspect read evidence and analyst agreement

```sh
java -jar omicsmatic.jar reviewer pileup-summary --svg sample.ZFHX3.svg --out pileup-evidence
java -jar omicsmatic.jar reviewer graph-evidence --reads sample.realign.bam --locus ZFHX3 --out graph-evidence
java -jar omicsmatic.jar reviewer review-verdicts --input study-table.tsv --out review-run
```

- **Displayed allele evidence.** `alleles.tsv` identifies each visible repeat by haplotype, left-to-right ordinal, motif and copy count. It checks the label against the motif rectangles and bases. Matched depth is the number of overlapping read bases of the repeat node's color divided by the displayed repeat length. Opacity differentiates fragments consistent with one haplotype from those consistent with multiple haplotypes. `positions.tsv` also reports gray bases and their letters at each zero-based repeat position. These pool mismatches and soft clipping. Check the original metrics when a zero-copy repeat has no arrow. [Drawing code](https://github.com/Illumina/REViewer/blob/v0.2.7/reviewer/app/LanePlot.cpp) · [Depth method](https://github.com/Illumina/REViewer/blob/v0.2.7/reviewer/metrics/Metrics.cpp)
- **Graph evidence before haplotype assignment.** `nodes.tsv` counts reads, node visits and bases consumed by each graph CIGAR operation. `events.tsv` locates mismatches, insertions, deletions and soft clips by record, read, mate, graph node, visit and zero-based query and node offset. Sequence is in BAM storage orientation. A read may visit a repeat node several times. Use the matching catalog to identify the node. [Graph-alignment reader](https://github.com/Illumina/REViewer/blob/v0.2.7/reviewer/app/Aligns.cpp)
- **Analyst concordance.** Supply the original sample, locus, PCR, ExpansionHunter and analyst verdict columns. Outputs cover cross-analyst disagreement and agreement with PCR under the grouping rules in the methods study. [Independent study and clinical comparison](REVIEW.md)

## What the frozen examples reproduce

The original v0.2.7 executable regenerated all 13 human examples distributed with its source. Java recovered all 26 reported repeat lengths and all 26 allele depths to the original output precision. A separate SVG reader agreed on every displayed repeat band, and an independent SAMtools readback checked 4,982 graph alignments and 9,488 nonmatch events. [Aggregate comparisons](NATIVE-COMPARISON.json) · [Comparison script](../../../tools/literature/reviewer/native_compare.py)

All 13 archived SVGs differed in file bytes from the regenerated plots. All 13 unordered genotypes agreed. In one JPH3 example the two haplotypes exchanged display order. Even after matching alleles by motif and size, displayed mean depth differed by up to 3.72 reads per base. Use the underlying genotypes and quantitative evidence when comparing figures across runs. [Tagged examples](https://github.com/Illumina/REViewer/tree/v0.2.7/reviewer/tests) · [Verified scientific retention](NATIVE-RETENTION.json)

## SCA4 study results

The authors' four figures made without a forced interruption reproduce the reported short-read genotypes. In eight figures made with a compulsory interruption, the apparent expanded allele was larger than the reported short-read call. The patients' graph-alignment BAMlets require controlled access. The published figures could be inspected directly. A separate run used both graph designs on 91 public control genomes. All 182 pileup SVGs and all 364 metrics and phasing tables matched direct execution of the original binary byte for byte. [Paper, figures and limitations](PAPERS.md)

## Warnings and recovery

**Exit 3 means a prerequisite is missing.** Restore the named input, matching index or original executable and run again in a fresh directory. **Exit 2 means invalid input or a failed analysis.** Read the named error in `WARNINGS.md`. For SVG geometry errors, use the unscaled original v0.2.7 plot. For graph input errors, use a graph-realigned BAMlet from the matching catalog. The study record documents ambiguous read placement and the effect of forcing an interruption in the catalog. [Study evidence](PAPERS.md) · [Original setup](ORIGINAL.md)

[Packaged software checks](BUILD.json) · [Frozen examples and original metrics](NATIVE-COMPARISON.json)
