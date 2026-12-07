# fineSTRUCTURE in the 250-paper cohort

Two papers applied fineSTRUCTURE, ChromoPainter and ChromoCombine. P041 Supplementary Note 4 specifies default CHROMOPAINTER settings and the use of chromocombine to combine chromosome matrices. It gives no separate version for these programs. P180 Methods paragraph 16 names CHROMOPAINTER version 2 and ChromoCombine. The third mention, P175, attributes a Taiwanese population analysis to an earlier publication by Lo and colleagues. The audit checked the names, repository aliases and method citation against all 250 SHA-256-identified primary articles. [Source audit](SOURCE-ROLES.json)

| Study | Reported analysis | Public result checked |
| --- | --- | --- |
| P041, Australia and Papua New Guinea | fineSTRUCTURE 4.0.1, main Methods paragraph 74 and Supplementary Note 4 | All 23 terminal groups, 22 internal clades and 74 positive clade/population counts in Extended Data Fig. 4A. The Tiwi clade contains 34 people, 19 from Bathurst and 15 from Melville. |
| P180, Armenians | CHROMOPAINTER v2 followed by fineSTRUCTURE 4.1.1, Methods paragraphs 16–17 | All 86 printed groups, 85 internal clades and 676 positive clade/population counts in Fig. S10. Chromosome 22 was independently phased on all 36 deposited whole genomes. |

## P041

Supplementary Note 4 selected 78 unrelated participants. Nineteen were from Tiwi-Bathurst, 15 from Tiwi-Melville, 13 from Galiwinku, six from Titjikala and 25 from five PNG highlands groups. The authors report one million burn-in iterations, one million sampling iterations, a sample every 1,000 iterations and 23 clusters in their maximum a posteriori partition. Extended Data Fig. 4A prints those 23 terminal clusters and the geographic composition of each. The tree and count table linked below use generated cluster labels C01–C23 in figure order. [Primary paper, Extended Data Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/#Fig9) · [Paper and supplement restore pointers](STUDY-REFERENCES.json)

A sweep along the printed branch joins and a separate pixel-connectivity calculation recovered the same 45 descendant sets. Across successive cuts in the drawing, the cluster counts are 1, 2, 3, 5, 9, 13 and 23. The 34 Tiwi observations span ten terminal clusters and share a clade containing no other displayed population. Panel C displays a 78 × 78 coincidence matrix. Eighteen cross-region pairs passed the specified colour-intensity cutoff in both orientations, all between the two Tiwi groups. The figure renders the diagonal nearly white. Its raster colours support that display comparison only. The source chain and full numerical coincidence matrix are unavailable for this replay. Participant genomics are governed by the NCIG Governance Framework in NCI project TE53. We used the open aggregate display. [Published aggregate tree](paper-topologies/P041-ED4A.nwk) · [Aggregate counts](paper-topologies/P041-ED4A-counts.tsv) · [Numerical comparison](STUDY-COMPARISON.json)

## P180

The study describes 926 people and 482,117 autosomal SNPs. It reports SHAPEIT5 with the 1000 Genomes Phase 3 panel, ten CHROMOPAINTER v2 EM iterations on chromosomes 1, 4, 15 and 22, whole-autosome all-against-all painting, 100,000 fineSTRUCTURE burn-in iterations and two million sampling iterations thinned every 10,000. The retrieved Figshare deposit has two VCFs of 36 individuals and a separate PLINK set of 23. The VCFs contain mostly unphased calls and some local GATK phase. The deposited materials do not supply the authors’ entire phased cohort, genome-wide copying matrix or sampled partitions. Fig. S9 truncates chunk counts above 100. [Primary methods and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/) · [Public genotype deposit](https://doi.org/10.6084/m9.figshare.27277578)

The 86 terminal annotations in Fig. S10 sum to **915 people across 58 named populations**, 11 fewer than the stated analysis size. The discrepancy remains unresolved. The 36 Armenian observations fall in three neighboring leaves with an MRCA of 41. They comprise 13 Central Armenians (CA), 11 Western Armenians (WA), seven Eastern Armenians (EA) and five Sasun, accompanied by three Assyrians, one Syrian and one Turkish individual. Sasun is the sister of the other two terminal clusters. An independent OCR reading verified all 86 count vectors. Three rows required a closer crop. All four Armenian regional totals agree with the original WGS Table S1, splitting the five named Sasun entries from the Central Armenian section. Table S2 has 42 population labels matching Fig. S10 verbatim. Forty have a source row with the same group count, while 34 have the same count after pooling all sources of that name. The table lists several analysis-specific inclusion flags but omits a fineSTRUCTURE flag. [Published topology](paper-topologies/P180-S10.nwk) · [Count transcription](paper-topologies/P180-S10-counts.tsv) · [Independent count checks](P180-LABELS.json)

On the denser deposited VCF, independent phasing used SHAPEIT5 5.1.1 and the public 2,504-person Phase 3 reference panel on GRCh37 chromosome 22. Of 12,511 biallelic SNPs, 12,474 passed the stated frequency, missingness and Hardy–Weinberg cutoffs in this 36-person panel. Exact coordinate and allele intersection retained 12,423. All 447,228 diploid allele dosages agree before and after phasing. There were 144,122 heterozygotes, including 138,210 initially unphased. The resulting 72 haplotypes span 0.72367339 Morgans. These are genuine phased inputs from the public Armenian study. The standalone original ChromoPainter v2 completed ten EM updates for all 36 recipients. The original standalone ChromoCombine 0.0.4 applied to these chromosome 22 paintings printed a correction factor of 0.394169633. The native estimate of 0.3941696334402337 used all 1,260 ordered nonself pairs. On the four study-selected chromosomes, the 36-person independent analysis retained 157,749 SNPs and produced a correction factor of 0.436740221. With the original 0.0.2 clustering release, the five Sasun people shared one cluster in zero of 201 saved draws and their fitted-tree common ancestor contained 33. The paper used 4.1.1, all autosomes and a 926-person panel. [Four-chromosome study and posterior comparison](P180-FOUR-CHROMOSOMES.md) [Original combination and historical regional-output discrepancy](CHROMOCOMBINE.md) [Phasing receipt](P180-PHASE.json) · [Reference panel and software recovery](STUDY-REFERENCES.json) · [Adapter diagnostics](ADAPTER-DIAGNOSTICS.json)

## Recheck the figures

Restore the original P041 article and the P180 supplementary PDF using the versioned reference manifest. Poppler extracts P041 Extended Data Fig. 4 from page 17 and P180 Fig. S10 from supplementary page 11. Give the first extracted RGB PNGs the names shown below. P180 image 001 is the transparency mask.

```sh
pdfimages -f 17 -l 17 -png P041.pdf P041-ED4
pdfimages -f 11 -l 11 -png P180-mmc1.pdf P180-S10
cp P041-ED4-000.png P041-ED4.png
cp P180-S10-000.png P180-S10.png
python tools/literature/finestructure/study_figures.py . decoded-figures
python tools/literature/finestructure/study_clades.py --jar omicsmatic.jar \
  --figures docs/literature/finestructure/paper-topologies \
  --oracle decoded-figures/FIGURE-CLADES.json --work new-clade-check --receipt comparison.json
```

The figure extractor uses NumPy and Pillow. The original label check also uses Tesseract and the two publisher Excel workbooks. The catalog includes the public aggregate inputs for direct use with the packaged clade command. [Label verifier](../../../tools/literature/finestructure/study_labels.py) · [Per-clade verification](../../../tools/literature/finestructure/study_clades.py) · [Native command guide](NATIVE.md)
