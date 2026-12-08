# IBDseq r1206 on measured human pedigrees

The 1000 Genomes high-coverage panel lets us check whether the software preserves genotype calls, LD pruning, identity-by-descent (IBD) segments shared between people, and homozygosity-by-descent (HBD) segments within one person. We selected 22 disjoint parent–child trios (66 people, 44 parent–child pairs) from the published NYGC pedigree and extracted one 250 kb interval on GRCh38 chromosome 22, positions 20,000,001 through 20,250,000. The input is the 3,202-sample October 2020 raw, annotated 30× callset. [Public study and data](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/) · [Panel extraction](../../../tools/literature/ibdseq/review_panel.py) · [Versioned reference recovery](REVIEW-REFERENCES.json)

The interval contained 12,057 records and 795,762 sample genotypes, including 6,545 missing or partially missing calls. Of 1,045 sites annotated with multiple alternate alleles, 161 had at least three observed alleles among these 66 people. We kept the multiallelic records intact. Two established reference families and 20 additional trios sampled at regular intervals through the ordered eligible families make the selection reproducible. These counts describe the selected interval and pedigrees.

| Input or parameter changed from defaults | Markers passing allele count | Markers retained after LD thinning | Markers excluded by LD | IBD segments | Parent–child pairs with a call, of 44 | HBD segments |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original genotype and quality fields | 1,864 | 172 | 1,692 | 26 | 21 | 0 |
| Remove quality field, preserve genotype calls | 1,864 | 172 | 1,692 | 26 | 21 | 0 |
| Mask observed genotype calls with GQ below 20 | 1,774 | 151 | 1,623 | 35 | 31 | 0 |
| Maximum LD r² of 0.5 | 1,864 | 465 | 1,399 | 368 | 44 | 25 |
| Minimum segment LOD of 1 | 1,864 | 172 | 1,692 | 249 | 42 | 15 |
| Maximum allele error probability of 0.01 | 1,864 | 172 | 1,692 | 26 | 22 | 0 |

The packaged `ibdseq detect` and the original r1206 release produced byte-identical IBD, HBD and LD-exclusion files for each of the six profiles. All seven scientific log statistics matched on every run. [Aggregate comparison](REVIEW-COMPARISON.json) · [Verified private archive](REVIEW-RETENTION.json)

The original r1206 command uses the GT field. Dropping GQ left its three scientific output files byte-identical. Explicitly masking the 34,158 complete calls with measured GQ below 20 changed the output. The program counts copies of the second most frequent allele for its minimum-allele filter. Its defaults include a maximum LD r² of 0.15, minimum segment LOD of 3 and maximum allele error probability of 0.001. [Original release](https://faculty.washington.edu/browning/ibdseq.html) · [Profile comparison](../../../tools/literature/ibdseq/review_profiles.py)

The relaxed LD threshold yielded calls in every selected parent–child pair, six parental couples and 279 additional pairs. The short interval, family structure and population mixture limit biological interpretation. These data measure changes to software outputs under different settings. They do not supply genome-wide sensitivity, specificity or independent truth for HBD calls.

The method paper reports measured chromosome 1 analyses of 2,432 UK10K participants and 365 1000 Genomes Phase 1 participants. Their UK10K analysis took 29 hours over approximately 539,000 variants on 12 threads. Their European Phase 1 analysis took 52 minutes over approximately 175,000 variants on six threads. The paper used controlled UK10K data and an older 1000 Genomes callset. Its simulation accuracy and separate SEQERR estimates are outside this benchmark. [Published method](https://doi.org/10.1016/j.ajhg.2013.09.014) · [Checked publication figures](REVIEW-PUBLICATION.json)
