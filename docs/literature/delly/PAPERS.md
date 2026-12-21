# DELLY in the 250-paper catalog

P042 applied DELLY 0.7.6 to paired tumor–normal whole genomes. P082 lists Delly2 in two copies of the same software statement. Its manuscript, supplementary PDF, public README and eight analysis notebooks supply no DELLY-specific command, version or result. The paper attributes its primary single-cell structural variant calls to scTRIP. The audit checked all 250 source XML hashes. [Source roles](SOURCE-ROLES.json) · [P042](https://doi.org/10.1038/s41586-025-09812-3) · [P082](https://doi.org/10.1038/s41588-024-01999-x) · [P082 figure code](https://github.com/amleppa/scNOVA-CITE_paper/tree/34dba322b1be72b40ca4c0e76fe31fada5668f66)

## P042 breast cancer study

Kim and colleagues required at least two variant reads in the tumor, at most one in the matched normal, mapping quality of at least 15, and population allele frequency of at most 5% in a panel of normals. They manually curated calls in the Inocras Genome Viewer. The article leaves the support field, normal-panel membership and allele denominator unspecified. Its adjacent rules for SNVs and small indels have different cutoffs. The Figure 3 script starts from PASS VCFs, assembles paired breakpoints, and counts distinct tumors for each orientation in 5-Mb tiles. It adds opposite orientations across different tiles, halves their sum on the diagonal, and applies a strict upper bound to the tile endpoints. [Methods and Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) · [Original R code](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_3/structural_variation_and_copy_number_variation_landscape.R)

The clinical supplement confirms 904 prospective and 460 retrospective participants. PAM50 was recorded for 1,209, including 492 luminal B, 252 basal-like, 242 HER2-enriched, 204 luminal A and 19 normal-like tumors. The other 155 entries were missing. Table ST10 reports mean read depths of 37.85 in tumor and 20.96 in matched normal. The paper's total of 208,540 SVs agrees with its 10,929,118 total mutations when added to the SNVs and indels. Its 162,988 local and 45,266 distal/interchromosomal SVs sum to 208,254, leaving 286 events unaccounted for in the printed breakdown. Both percentages round correctly. Counts also give 11/15 luminal B among the recurrent chr8/11 cases, 110/1,364 patients with NRG1 structural variants, 121/166 disruptive NRG1 events and 17/1,364 fusion cases. [Published results audit](STUDY-PUBLISHED.json) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx)

[Count paired breakpoints or render supplied counts](PAIRED-TILES.md) with `delly p042-tiles`. Compare the directional count to distinct tumors before interpreting a recurrent pair.

The ten example SVs from distinct tumors occupy ten tile pairs, disjoint from the ten rows of the released cohort tile table. The original R counting expressions and an independent implementation agree on all 20 tested tile pairs. Five released cohort tiles have positive counts, with a largest value of 107. The small example cannot regenerate those cohort counts. [Original example files](https://github.com/RyulKim-Inocras/breast_cancer/tree/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data)

**Clinical filtering was skipped.** The raw WGS is under controlled EGA access and the public viewer landing page requires login. Replaying the authors' analysis requires their genotype-level calls, normal-panel data, support-field convention and manual review decisions. [EGA study](https://ega-archive.org/studies/EGAS50000001377) · [Viewer](https://open.cancervision.com/) · [Audited source files](STUDY-INTAKE.json)

## Independent HCC1395 tumor–normal benchmark

The SEQC2 release contains 11 Illumina DELLY 0.7.8 callsets from technical replicates of one matched cell-line pair. Each original VCF names the tumor but omits the second genotype column's label. The study design, genotype pattern and four-site alignment replay support assigning the second column to the matched normal. A derivative adds that label and collapses 3,426 byte-identical duplicates among 12,216 rows, leaving 8,790 calls across the 11 files. The native parser rejects the unmodified malformed example. Swapping the sample roles eliminates every call under the conventional three measured gates. [Benchmark publication](https://doi.org/10.1186/s13059-022-02816-6) · [NCBI callsets](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/SVs/VCFs/) · [Reference scores](STUDY-SEQC2.json)

For one-to-one matching, variant type and chromosome pair must agree, and both breakpoints must meet the specified tolerance. Chromosome order may reverse. An interchromosomal DELLY BND maps to TRA. Complex BND truth events are kept separate. The reference incorporates Illumina evidence. Its matches quantify agreement, and calls outside the reference can include genuine events. [Curated Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC9746098.1/13059_2022_2816_MOESM4_ESM.xlsx)

| Both-end tolerance | Median matched per replicate | Median fraction of calls matching | Median coverage of 1,788 reference events |
|---|---:|---:|---:|
| 100 bp | 483 | 60.37% | 27.01% |
| 500 bp | 487 | 60.84% | 27.24% |
| 1,000 bp | 487 | 60.96% | 27.24% |

All 8,790 calls pass the three measured gates when split-read support (RV) is used for precise calls and paired-end support (DV) for imprecise calls. Using only DV gives a median of 480 calls per replicate, using only RV gives 715, and using their sum gives 783. At 500 bp the median overlap with the 1,506 reference events supported by at least two non-Illumina technologies is 415. The median for the 948 reference events lacking Illumina support is two. No directly called insertion matches the 551 curated insertions under these criteria. [Full profiles and denominators](STUDY-SEQC2.json)

### Direct genotyping and normal-panel limits

The first published replicate contains four chr21 deletions. We reran original DELLY 0.7.6 on targeted slices of the tumor, its matched normal and the first 20 distinct CEU sample names in the public high-coverage 2,504-sample IGSR index. The public SEQC2 reference chromosome has 46,709,983 bases. It differs at 2,050,051 positions from the archived UCSC hg38 chromosome 21, so the exact SEQC2 sequence was retained. A separate 250-kb region supplied reads for estimating library properties. Reads with mates on another chromosome were excluded. All four tested deletions were intrachromosomal and classified as precise. The tumor carried each deletion heterozygously, with 14, 18, 16 and 13 variant junction reads in coordinate order. The matched normal was homozygous reference at all four, with zero variant junction reads. All left breakpoints agree exactly with Table S4 and all four DELLY right breakpoints are one base higher. [Four-site comparison](STUDY-PANEL.json) · [IGSR index](https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index)

All 80 normal-panel genotypes had GQ ≥20 and at least ten reference-plus-alternate junction reads. Each site had zero alternate alleles among 40 called alleles. With independent allele sampling, the one-sided 95% binomial upper bound is 7.22%, above the paper's 5% cutoff. This small single-population panel supplies measured frequencies for four sites. Each of the 11 replicates contains the same four coordinates, allowing the verifier to identify the correct record IDs in each file. Other calls retain an unknown panel frequency. [Panel evidence](STUDY-PANEL.json) · [Packaged comparisons](STUDY-NATIVE.json)

The packaged verifier checked 43,966 decision rows in 59 profiles. Across the replicates, the standard read-support interpretation passed all 44 observations at the four empirically genotyped sites and marked the other 8,746 untestable. With DV alone 10 passed, with RV alone 44 passed, and with the sum 43 passed. The initial package refused a relative filename for the joint BCF. The corrected binary produced the same 59 evidence tables as the initial absolute-path control. [BCF regression and scientific comparison](STUDY-BCF-PATH.json)

## Reproduction and recovery

Run the scripts from `tools/literature/delly`, setting `WORK` to a new private directory, `VERIFIERS` to the absolute directory containing the scripts and `JAR` to the packaged application. The study comparison uses R with dplyr, samtools, bcftools and the qualified original DELLY 0.7.6 runtime.

```sh
python3 study_intake.py "$WORK"
python3 study_p042.py "$WORK"
python3 study_seqc.py "$WORK"
(cd "$WORK" && python3 "$VERIFIERS/study_panel.py")
python3 study_native.py "$WORK" --jar "$JAR" --run-label native
```

The source receipts contain URLs, checksums and generation-specific restoration commands. The private scientific products and full recovery inventory are held under `~/.local/share/omicsmatic/delly/study-v1` on the authorized host. [Public references](STUDY-REFERENCES.json) · [Private custody](STUDY-PRIVATE-RETENTION.json)
