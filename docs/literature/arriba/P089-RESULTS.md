# Arriba in two human lymphoma cell lines

Both public RNA-seq libraries recovered features reported in Extended Data Figure 7b. In SUDHL6, three high-confidence splice junctions connect PVT1 exon 1 to ZCCHC7 exon 3. In RCK8, one medium-confidence junction connects the CD274 3′ UTR to an antisense site 32,369 bases downstream of ZCCHC7. [Published figure](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703697/#Fig15) · [Feature-by-feature comparison](P089-ENDPOINTS.json)

| Public library | Paired reads aligned | Arriba passing rows | Discarded rows | VCF breakends |
| --- | ---: | ---: | ---: | ---: |
| SUDHL6, SRR19938568 | 66,359,172 | 43 | 378,745 | 86 |
| RCK8, SRR19938574 | 62,974,140 | 60 | 340,211 | 120 |

Each complete STAR 2.7.3a alignment was provided to the original Arriba 2.3.0 binary and the project command. Both passing and discarded tables matched byte for byte in each library. The original Arriba converter and the native Java converter also produced identical VCF files for all passing rows. [Alignment, caller, VCF and split-read comparisons](P089-STUDY.json)

**SUDHL6.** Eight passing rows name PVT1 and ZCCHC7. Three join distinct annotated PVT1 exon-1 ends to the same ZCCHC7 exon-3 splice site. An independent scan of the alignment found 235, 103 and 12 distinct split-template names at those exact junctions. This exon topology is consistent with the authors’ intron-1/intron-2 rearrangement. The RNA alignments do not locate its intronic DNA breakpoints. The paper describes a retained RING zinc-finger domain and depicts a 204-amino-acid product. Arriba’s domain reference annotates a retained zinc knuckle for these rows, and its peptide field is empty. The protein length and domain classification remain unverified. [Original panel and table](PUBLISHED-FIGURES.json) · [Exon assignments and support](P089-ENDPOINTS.json)

**RCK8.** No passing or discarded row has both CD274 and ZCCHC7 as literal gene labels. Passing row 38 has CD274 and the intergenic label `RP11-397D12.4(6084),GRHPR(32148)`. Its GRCh37 coordinates are chr9:5,469,537 and chr9:37,390,515. The first falls in the CD274 3′ UTR. The second lies 32,369 bases beyond the annotated ZCCHC7 gene end in the opposite transcriptional orientation. Arriba reports 3 and 4 split reads on the two sides. The independent alignment scan counted 9 distinct template names at the exact endpoints. The published panel supplies approximate distance, orientation and transcript features. [Regional match and strand reconstruction](P089-ENDPOINTS.json)

**Scope and recovery.** The authors report the program versions and IGV review. Their exact RNA caller parameters and nucleotide coordinates are unavailable. This reconstruction uses the GRCh37 build described in the source GEO records, Ensembl release 87 annotations and Arriba 2.3.0 reference tables. The reported primary-tumour cases require controlled access. Six complete, compressed TSV and VCF reports are retained privately on the authorized analysis host with uncompressed and compressed SHA-256 digests and restore commands. [Reference generations and restoration](PAPER-REFERENCES-GCS.json) · [Private result retention](P089-RESULTS-RETENTION.json)
