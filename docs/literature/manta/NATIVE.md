# Native Manta review

```sh
omicsmatic manta review-loci --vcf somaticSV.vcf.gz --targets lymphoma-loci.bed --out junctions
omicsmatic manta review-bedpe --input BCL2_MYC.bedpe --targets lymphoma-loci.bed --out published-junctions
omicsmatic manta read-frequency --input SV_read_count.txt --support-column All_Junction_Supporting_Reads \
  --ref-a-column RefRead_geneA --ref-b-column RefRead_geneB --reported-column fraction --out frequencies
```

**Target intervals** use BED columns for contig, zero-based start, exclusive end and name. Match the input assembly and contig names. `review-loci` accepts plain or gzip-compressed eight-column VCF or VCF with properly named genotype columns. The default selects PASS junctions with a reported 1-based breakpoint inside a target. Both members of a BND pair must pass. FILTER `.` denotes an unassessed record. Use `--filter all` for candidate callsets or a sensitivity analysis.

**Junctions** retain their original associations. The reader pairs BND records by reciprocal MATEID, validates strand and contig, and checks each ALT coordinate against its mate’s POS and CIPOS. The two recorded POS anchors determine point overlaps. Each original junction keeps its EVENT tag. Historical INV3 and INV5 records represent separate inverted junctions. Missing mates, incompatible reference sides and unsupported alleles yield UNRESOLVED. The evidence reports retained reference sides as left or right. [Manta 1.4.0 conventions](https://github.com/Illumina/manta/blob/v1.4.0/docs/userGuide/README.md)

**Overlap options** answer different questions. `--coordinates confidence` checks the supplied CIPOS and CIEND ranges. An absent interval falls back to its point coordinate. A paired BND uses each mate’s own CIPOS. `--match span` also checks the intervening reference interval for a same-contig DEL, DUP or INV. Insertions use their reported anchors. Each translocation contributes two endpoint intervals. The selected VCF preserves input order. Read `evidence.tsv` for all decisions, `matches.tsv` for selected target hits and `support.tsv` for each sample’s PR/SR fields. Support is reported once per source row. Counts shared by two mates describe the same junction.

**Published coordinates** use `review-bedpe` with named CHROM_A, START_A, END_A, CHROM_B, START_B, END_B and ID columns. The selected BEDPE preserves all other columns. The command intersects the supplied half-open endpoint intervals. The audit identifies repeated patient IDs by source row number. The paper’s plotting windows, transcript spans and feature intervals produce distinct results. [Study comparisons](PAPERS.md)

**Published allele frequency** is `2S/(2S+A+B)` for junction-spanning reads S and reference counts A and B. `results.tsv` retains the original values, the computed frequency, its signed difference from an optional reported value and an explicit status. Missing counts or a zero denominator produce a dot. Manta’s PR and SR fields describe different evidence from the three worksheet counts. [P089 and source data](https://doi.org/10.1038/s41588-023-01561-1)

**Independent checks** use the original paired Manta 1.4.0 demonstration and joint 1000 Genomes calls. The scripts compare all selected source records and each named sample’s support against BCFtools, including empty and unscored files and confidence-shifted breakends. [Paired demonstration](NATIVE-DEMO.json) · [Joint germline calls](NATIVE-JOINT.json)

The original paired demonstration contained five passing somatic records representing three junctions. Two breakend records paired at exact coordinates, two paired through their reported confidence intervals, and one record described an inverted junction. The normal-only call set was empty. Across twelve additional germline profiles, the Java selection and independent BCFtools queries agreed on all five scored variants, 78 candidate variants and 70 candidate small indels from the two-person input. Each numerical comparison used the source’s applicable FILTER selection. [Paired verifier](../../../tools/literature/manta/native_demo.py) · [Germline verifier](../../../tools/literature/manta/native_joint.py) · [Independent SEQC2 benchmark](REVIEW.md)
