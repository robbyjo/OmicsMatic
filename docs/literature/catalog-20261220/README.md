# Omics and GWAS tools in 250 papers

**Protein groups with zero intensity.** [Read P014 or a proteinGroups.txt export](../protein-groups-audit.md) to compare peptide support, coverage and intensity by sample. Keep the seven P014 zeros with peptide support and review the 14 total differences. Licensed searches remain skipped.

**More than two categories?** [Run an exact Fisher test](../fisher-tables.md) with every observed cell, including zeros. R006 Table 8 uses different observed group sizes for the two tests.

**Only PP3 and PP4 available?** [Review reported colocalization probabilities](../coloc-reported.md) without filling in missing hypotheses. R035 uses separate decisions for plasma proteins and primary tissues. Check allele order before interpreting effect directions.

**P235 block lengths.** [Call or review PLINK 1.9 blocks](../plink-blocks.md) and compare regional maxima. All 15 regional runs matched direct PLINK. The paper’s autosome-wide percentiles remain unresolved.

**Combine scores by participant.** The [PLINK 2 and Java score workflow](../plink-score.md) applies PRS-CS weights, checks the scored alleles and sums the chromosome reports. Require all 22 autosomes for genome-wide scores. For P088, remove the effects of ten ancestry PCs before standardization.

**Check which error rate you need.** [P032 spectrum-level q-values](../human-psm-qvalue.md) concern existing interact reports only. Keep them separate from the SAINTexpress interaction BFDR and the paper’s original MaxQuant search.

**Check the iBAQ charge setting and zero counts.** The [Java measurement workflow](../ibaq/evidence.md) reads paired settings, checks raw-file assignments and preserves undefined values. Five human exports supplied 51,635 numeric comparisons. P230 still lacks original linked features.

**Check MaxQuant settings and sample assignments before combining intensities.** [Native design and export checks](../maxquant-workflows.md) cover the P144 deposit and independent DDA and MaxDIA controls. Licensed search validation is pending.

**Check the shared prior in P201.** [GWAS decision intervals](../coloc-intervals.md) reproduced all 68 passing comparisons and 565 published ranges. Reweighting the released evidence to the prior stated in the paper left two passes. Read the warnings about unavailable and invalid grids.

**Check the neutral baseline before interpreting zero calls.** The [GATK copy-ratio guide](../gatk-copy-number.md) covers segmentation, native Java calling and the separate R006 workbook check. All 37 detailed totals agree. Churchill and study LOH calling remain open.

**Review prior sensitivity before interpreting H4.** [Java coloc analysis](../coloc-prior-diagnostics.md) matched all 4,506 P212 calls and sensitivity fractions. Inspect the 152 comparisons with invalid probabilities and the separate Table S9 discrepancies.

**Check signed LD before fine-mapping.** [SuSiE RSS diagnostics](../susie-rss-diagnostics.md) run in Java. Review allele-switch flags separately from residual outliers. The optional one-pass LD update follows the R045 script.

**Check dosage retention and fit status.** The [PLINK 2 workflow](../plink-dosage.md) runs dosage regression, clumping and LD, with separate Java cohort screening. Review [16 study records](../plink-dosage-papers.tsv) before choosing a model or reference panel.

**Check allele order before using an LD matrix.** The [Java PLINK LD command](../plink-ld.md) exports signed or squared correlations, paired counts and marker order. See the [13 study uses](../plink-ld-papers.tsv) for panel requirements and differences between strict and inclusive cutoffs.

**UMAP in Java.** Use [the native engine](../umap-native.md) for numeric matrices and weighted graphs, including BBKNN output. Check the [47 uses in 46 current papers](../umap-native-papers.tsv) before fitting a new layout. The Python adapter remains the default. The catalog counts UMAP once.

**Check cohort overlap before pooling.** The [Java METAL command](../metal-native.md) supports fixed-effect and sample-size analyses, genomic control before and after pooling, frequency summaries and heterogeneity. For shared participants, review [sequential correction](../metal-native.md#account-for-shared-participants) and check the frequency denominator before interpretation. See the [30-paper cross-reference](../metal-native-papers.tsv) for the scope of each reported use and the guide for the G845 rounding difference.

**Check the six P127 differences.** [REMETA and SuSiE conditioning](../remeta/README.md) covers two-stage ACAT and selection of conditioning variants from fitted credible sets. Java matched REMETA 0.9.0 on all 294 combinations of printed study components. Six recomputed totals differ from the published table by more than 0.0001 on the −log₁₀(P) scale. No significance call changed at P < 2.5 × 10⁻⁶.

[Calculate iBAQ denominators](../ibaq/README.md) from the matching human FASTA. Check the enzyme and minimum length. [Reconstruct iBAQ from evidence](../ibaq/evidence.md) using the matching assignment and charge rules. The prepared-intensity shortcut disagreed on 5,950 cells. P230’s original search remains pending.

[Search individual software releases](release-review.md) with `--release`. This review adds evidence for 149 uses in 88 papers. A release in a study software list can apply to only one analysis. Read the full version field and the [source anchors](release-review.tsv).

[Group colocalized signals for P234](../colocgroups/README.md) using the deposited tissue tables. The current edition corrects observation 2559. Here pcQTL refers to a principal component of expression. The original wording is preserved in the December 15 edition. See the guide for the Figure 2D discrepancy and the two ways to count GWAS hits across tissues.

[LDSC liability conversion](../ldscliability/README.md) rescales observed heritability, genetic covariance and their standard errors in Java. P035, P074, P088 and R022 report liability-scale estimates. Check both prevalence assumptions.

[Native LDSC preprocessing](../ldsc-munge/README.md) prepares signed Z scores and optionally checks allele compatibility. P200 names the upstream operation. R036 supplies an independent chromosome 1 comparison.

[Java PLINK clump reports](../plink-clump/README.md) cover index selection and secondary associations. The P076 paper uses p1 and p2 of 0.01 for the European comparison. Inspect the historical Windows differences before reusing tied leads.

[Seurat group summaries](../seurat-groups/README.md) add native Java counts, averages and dot plots. [Grouped heatmaps](../seurat-groups/heatmap.md) include P160 heart scores and P094 display profiles. The original P094 matrix remains unavailable. P187 uses the available dXbg layer. The P200 check groups by stage only. The Seurat label retains its primary adapter status.

[Seurat module scoring](../seurat-module/README.md) now computes AddModuleScore in Java for a normalized layer. Inspect feature coverage before comparing signatures, especially the P167 gene lists in supplementary sheets 8 and 11.

[PLINK meta-analysis for P072](../plink-meta/README.md) pools fixed and random effects in Java. The three release profiles matched their respective executables on 22,945 markers from two public comparison cohorts. The published standard error calculation remains unresolved.

[MAGMA cell-type comparisons](../magma-celltyping/ASSOCIATIONS.md) recalculate adjustment separately by model across all factors and a focal subset. The P035 example uses 180 existing raw results and compares 30 published associations per model.

[Seurat marker verification](../seurat-wilcoxon.md) recalculates raw and adjusted Wilcoxon probabilities in Java for groups that used all cells. Eight Seurat use summaries mention Wilcoxon tests. The numerical controls use synthetic data and the Seurat 5.6.0 base R 4.6.1 profile. Sampled groups and logistic regression receive structural checks only.

[LoupeR 1.1.4 for P087](../louper-export.md) includes tested Java and R Matrix input preparation. Licensed export remains pending. Users provide their own converter and eligible data.

The December 20, 2026 UTC edition covers 66 primary articles from *Nature*, 104 from *Nature Genetics* and 80 from the *American Journal of Human Genetics*. Eligibility uses the first publication date, December 20, 2023 through December 20, 2026 inclusive. The selected papers span December 20, 2023 through October 2, 2026. This is a dated selection of primary studies. It will need another update as the cutoff moves.

| File | Contents | How to join |
| --- | --- | --- |
| [Papers](papers.tsv) | 250 distinct DOIs, with first publication, authors, journal, PMID and PMC links | `paper_id` |
| [Reported uses](tool-uses.tsv) | 4,284 uses across 3,889 distinct paper and tool pairs | `paper_id` and `tool_id` |
| [Additional release evidence](version-evidence.tsv) | 157 citations, including 69 that supplement blank primary versions | `observation_row` counts data rows in this edition from one |
| [Implementation status](implementation-status.tsv) | 1,023 labels including methods, runtime environments and reference resources | `tool_id` |

[R006 human panel alignment](../isis.md) uses FASTQ and an Illumina manifest. Read the comparison limits for the archived Isis controls before choosing a profile.

[R006 Tapestri DNA quality checks](../tapestri.md) use an existing single-run v2 export. Original FASTQ processing and patient replication remain pending.

[R047 cross-ancestry collapsing tests](../ukb-collapse-meta/README.md) combine aggregate carrier tables or regression effects. Check single-stratum and precision warnings before interpreting results.

[R004 endometriosis GWAS](../heca-fgwas/README.md) prepares the GRCh38 summary table, computes regional evidence with explicit priors and plots supplied estimates. Check the assembly, prior settings and partial-panel warning. The original cell-type fit remains unverified.

[P021 cortical gene selection](../pge-dlpfc-h5ad/README.md) filters aligned X and raw genes with AnnData, then ranks variable genes by Source in Java. Supply log expression and check the raw feature order. The public comparison uses two independent cortical sections. The original cohort requires separate access.

[Native pandas operations](../pandas-tables/README.md) cover P011 breakpoint support and shared condition labels, P209 map interpolation and counts, and R046 sample participation. Check the optional annotation and missing-age warnings.

The index counts a label once even when multiple releases or operations were reported. It lists 502 labels with tested native Java operations and 399 with tested upstream adapters. All 901 labels link to their implementation source. Another 23 labels refer to validated families. Of the current labels, 11 lack implementations and 8 require review. A tested operation does not establish equivalent support for every application of a tool. Inspect [command prerequisites](../omics-catalog.md) before running a study analysis.

## What changed

[Sequenza](../sequenza.md) was used for P042 tumour purity, ploidy and segmented copy number (3.0.0) and P137 allele-specific copy number (2.1.2). The P137 Methods also identify Polysolver typing and mutation analysis, MuTect and LOHHLA. These six observations have separate article citations. [LOHHLA numerical estimation and review](../hla-copy.md) starts with depth and mismatch count tables. Check the historical ploidy and keep the discordant calls for manual review. [POLYSOLVER](../polysolver.md) scores prepared human allele alignments, reviews paired profiles and filters supplied evidence. The original matched-pair study run remains pending.

The [P158 workflow](https://github.com/allie-burns/2025_Coda_NatureGenetics/blob/3b37a39fe3568878302a5a6efc89c4cff9ac8173/code/2_singleNuclear-RNAseq/1_runAlignments.sh) adds one observation for the SPLiT-Pipe merge of eight sublibraries. The article's Trailmaker record remains separate. See the [Java commands and full comparison](../trailmaker.md) for the scope of the processed expression checks.

A follow-up review adds fifteen observations to [P247, Locityper](https://www.nature.com/articles/s41588-025-02362-4). Its [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597825/), [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM1_ESM.pdf#page=6), [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM2_ESM.pdf#page=1) and [workflow](https://github.com/tprodanov/locityper-bench/tree/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2) distinguish software releases and operations. The supplementary comparison used Locityper 0.15.1. The main Methods report 0.18.0 and Minimap2 2.26-r1175. The comparison reused existing DeepVariant 1.1.0 calls. WhatsHap phase 2.3 preceded read tagging. RTG vcfmerge 3.12.1 combined the Sniffles and DeepVariant calls. See [ART Illumina](#reproduce-the-art-illumina-human-benchmark) for paired short-read simulation, seed handling and the archived quality comparison. See [Immuannot](#annotate-human-hla-and-kir-assemblies-with-immuannot) for assembly annotation, conversion and score replay. See [T1K](#call-and-review-human-hla-and-kir-with-t1k) for WGS calling and the archived evaluation. See [native reference counting](#count-human-reference-k-mers-with-jellyfish) for the Jellyfish and Locityper comparison. See [vt preparation](#prepare-human-vcfs-with-vt) for the new operation. The additional records follow R047 in the table so earlier row numbers are stable.

[Whole-genome sequencing of 490,640 UK Biobank participants](https://pmc.ncbi.nlm.nih.gov/articles/PMC12443626/) is R047. It contributed 98 observations for 62 distinct labels and 31 additional version citations. The [methods supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) identifies operations and stage-specific versions. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM2_ESM.pdf) supplies a second source for releases. The version list alone cannot establish a specific operation. For example, the exome and genome analyses used different DRAGEN versions. The array conversion used PLINK 1.9, separate from LD pruning and PLINK 2 file concatenation. Where the reporting summary lists only a general version, check the specific stage first.

P017 first appeared on December 18, 2023. Its 11 observations and three supplementary citations remain in the [December 15 edition](../catalog-20261215/README.md). The other 249 papers retain their identifiers, 4,163 observations and 122 citation links. Removing P017 from the current selection moves Alistat, ETE3, FastTree, HyPhy and Prokka out of this index. Their code and previous records remain available subject to the earlier publication status. This edition adds top-hit selection, array VCF compression and indexing, structural variant site merging, pre-merge lane QC, paired-read contamination assessment, Sanger demultiplexing and chromosome X heterozygosity QC.

```sh
java -jar omicsmatic.jar omics-catalog search --paper R047 --out ukb-methods
java -jar omicsmatic.jar omics-catalog search --paper R047 --id regenie --edition 3.2.5 --out association
java -jar omicsmatic.jar omics-catalog search --snapshot 20261215 --paper P017 --out historical
```

## UK Biobank single-cohort top hits

```sh
java -jar omicsmatic.jar ukb-loci --input associations.tsv --out ukb-hits
```

Supply a tab-separated UTF-8 file, plain or gzip. Use one cohort per run. Keep chromosome and trait names consistent. The command uses literal labels and treats `chr1` and `1` as distinct. Each trait, chromosome, position and variant ID combination must be unique.

```tsv
trait	chrom	pos	id	p
example	1	1000000	a	2e-11
example	1	1500000	b	1e-10
example	1	1700000	c	3e-9
example	1	3100000	d	5e-8
```

Use positive, one-based coordinates and decimal P values, including scientific notation. Do not enter negative log P values. For each trait and chromosome, follow the association analysis in paragraph 208 of the supplement. Start with P strictly below 5 × 10⁻⁸. Keep the smallest P and suppress its neighbors within 500,000 bases on either side. Repeat on the remaining candidates. Merge the selected leads into connected groups using gaps up to 1,000,000 bases and report the smallest P per group. These distances include the endpoint. In the example, a suppresses b, c survives selection and merges with a, and d fails the strict cutoff.

**Check the analysis definition.** The paper’s separate multi-ancestry analysis in paragraph 213 uses an inclusive significance threshold, region overlap and special treatment of the MHC. This command implements the single-cohort rule. It does not compare an imputed subset with the full genome or determine whether a locus is novel.

- `loci.tsv` gives the representative, leftmost and rightmost selected lead positions, number of leads and total significant rows represented. The two coordinates are lead bounds, without flanking sequence.
- `decisions.tsv` preserves input order. Every row is marked `top_hit`, `merged_lead`, `suppressed` or `not_significant` and linked to its selected lead and final representative when applicable.
- `summary.tsv` counts groups, candidates and decisions. `manifest.yaml` records the source hash and parameters.

**Warnings and recovery.** Always inspect `analysis-status.json` and `WARNINGS.md`. Missing input skips the analysis with **SKIP3**. Restore a readable table. Invalid fields or duplicate variant keys give **FAIL2**. Correct the indicated input and retry in a fresh directory. **NO_RESULT** means no qualifying variant. Confirm phenotype selection and scale. The paper gives no tie convention. Equal P values are resolved by position and then ordinal variant ID. Zero can reflect rounding or underflow, so review the original association output before using tied leads. Grouping records by trait and chromosome and sorting by position reduces memory use. Keep space for the decision table.

## Compress and index sorted array VCFs

The [methods supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx), paragraph 2269, reports bgzip compression and tabix indexing after array variants were converted, lifted to GRCh38 and sorted. The array paragraph gives no tool versions. Version 0.2.6 appears in the separate Vanguard CRAM passage in paragraph 2256. Its indexing role is outside this check.

```sh
java -jar omicsmatic.jar ukb-array-index --input sorted.vcf --out indexed
tabix indexed/array.vcf.gz 10:10000-11000
```

The first command uses the Java HTSJDK library included in the JAR. It creates `array.vcf.gz` and `array.vcf.gz.tbi` together. Keep them together and rebuild the index after changing the file. The second command illustrates a one-based inclusive query with [tabix](https://www.htslib.org/doc/tabix.html). It requires an installed copy. Skip that query if installation is unavailable.

* Use a plain UTF-8 VCF 4.1, 4.2 or 4.3. Supply eight fixed columns or FORMAT and sample columns. Include one contiguous block per chromosome, in nondecreasing position order. Equal positions retain their input order. Use printable ASCII chromosome names without a colon. The command preserves input bytes, including line endings.
* Use literal A, C, G, T or N alleles. Multiple distinct ALT alleles are supported. Symbolic alleles and breakends are outside this command. Coordinates start at one. The endpoint includes the REF span and any valid longer INFO/END. All endpoints must fit the TBI limit of 536,870,912. Use a CSI-capable workflow for larger coordinates.
* Input conversion, sorting, allele harmonization, genome build conversion, reference checks and concordance analysis remain separate. A readable index establishes access to rows. It cannot confirm that the assembly or alleles are correct.

**Check warnings before use.** Read `WARNINGS.md` and `analysis-status.json`. **SKIP3** means the input was unavailable. Restore the readable plain file. **FAIL2** means a format, ordering, option or I/O check failed. Resolve the reported issue and retry in a new directory. A header-only file reports **NO_RESULT**. Confirm the input selection. The command checks the decompressed data against the input hash and checks index access at the first and farthest positions of each chromosome. `manifest.yaml` records file hashes and counts.

### Reproduce the format checks

Use Python 3.11 or later and the [bgzip](https://www.htslib.org/doc/bgzip.html) and tabix utilities from HTSlib. The upstream comparison below used HTSlib 1.19. If these tools are unavailable, skip the comparison. The Java command itself needs no external executables.

```sh
python -I -B docs/literature/catalog-20261220/array_sites.py --source GCST90474458.tsv.gz --out control.vcf
python -I -B docs/literature/catalog-20261220/verify_array_index.py --java /path/to/java --jar omicsmatic.jar --bgzip /path/to/bgzip --tabix /path/to/tabix --vcf control.vcf --out array-check.json
```

[The projection](array_sites.py) verifies the first 8 MiB of the original compressed summary statistics linked above. It uses the first 50,000 records on chromosome 10 and checks their ordered allele strings against the site IDs. These are public whole-genome association sites used to exercise file handling. No participant genotypes or original study array files are included. Omit `--vcf` to run only the two synthetic controls.

[The independent check](verify_array_index.py) decompresses every BGZF block and compares each stream with the original bytes. It queries both the Java and upstream TBI indexes with tabix and compares each ordered result with a sequential scan. The fixtures cover duplicate positions, multiallelic sites, deletions crossing bin boundaries, multiple compressed blocks and empty regions. The external chromosome-wide query checks all 50,000 public records. Only the file contents and query behavior must agree. Different compression settings may produce different bytes and virtual offsets.

## Merge structural variant sites with svimmer 0.1

In the [R047 methods supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx), paragraph 130 describes merging calls across individuals after DRAGEN discovery and before GraphTyper joint genotyping. Paragraph 255 identifies [svimmer 0.1](https://github.com/DecodeGenetics/svimmer/tree/69b6d1078be2acd4eee76c5a032f44a6085bf2c6). The study does not specify merge parameters. This Java command uses that release’s defaults. No Python installation is required for merging.

```sh
printf '%s\n' first.vcf.gz second.vcf.gz > files.txt
java -jar omicsmatic.jar svimmer --input files.txt --chromosomes chr20,chr21 --out merged
```

List one plain, gzip or BGZF VCF 4.x per line. Use absolute paths or paths relative to the list. Include each file once. Supply a common assembly and literal chromosome names. The Java reader scans the files sequentially and stores selected calls in memory. For large collections, process one chromosome at a time. Keep input order fixed. In join mode the first file supplies the anchors.

| Option | Default | Effect |
| --- | --- | --- |
| `--max-distance` | 200 | Maximum difference in bases at each modeled endpoint, inclusive |
| `--max-size-difference` | 100 | Maximum difference in modeled lengths, inclusive. The upstream sentinel −1 means 400,000,000 |
| `--ids` | false | Include contributing variant IDs in INFO |
| `--ignore-types` | false | Permit cross-type matches, including unrecognized or missing SVTYPE |
| `--join-mode` | false | When true, preserve each first-file anchor and join every matching later record. A record can contribute to multiple anchors |

**Interpret the release’s grouping rules carefully.** Calls sort stably by start and modeled end in merge mode. The most recently created matching group wins. A candidate can match any existing member, subject to the release’s reverse search cutoff and the 10,000-base guard against chains that spread too far. The most frequent coordinate pair supplies the representative. Ties follow the order of a set of integer pairs in 64-bit CPython 3.12.3. The paper gives no Python build for that step. Other Python releases can choose a different representative. See [the upstream selection rule](https://github.com/DecodeGenetics/svimmer/blob/69b6d1078be2acd4eee76c5a032f44a6085bf2c6/utilities.py) and [Java tie handling](../../../src/main/java/org/jlinalg/cli/SvimmerTie.java).

Only deletions use the second breakpoint. For DEL, DEL_ALU and DEL_LINE1 the endpoint comes from END, then POS plus the absolute value of SVSIZE or SVLEN in that order. Without these fields the endpoint is POS. Other types are modeled as points. ALU, LINE1, SVA, DUP, CNV, INVDUP and INV group with INS. TRA groups with BND. This can group calls with different mate coordinates, orientations or reported lengths. The representative retains its original INFO type. The Java port applies the 0.1 rules without a 50-base minimum.

**Warnings and recovery**

* `merged.vcf` contains sites. Genotype and FORMAT columns are omitted. The first input supplies header metadata. ID and FILTER become dots and QUAL is zero. In join mode the count includes the anchor. Review `summary.tsv` for selected rows, sites and ties. `manifest.yaml` records input digests in list order.
* **Check downstream parsers.** The original STDDEV_POS header declares Integer although the values are decimal sample standard deviations. Repeated annotations can survive the original INFO cleanup. The command preserves the source output. Review existing annotations before processing a previously merged file. Keep original VCFs for genotype analysis.
* Read `WARNINGS.md` and `analysis-status.json`. Missing chromosomes in individual inputs generate warnings. **NO_RESULT** indicates zero sites. Check names and first-file anchors. **SKIP3** means required input was unavailable. Restore the list and readable VCFs. **FAIL2** requires checking the reported file number, line or option. The Java reader rejects malformed records and unsupported types by default. Correct the input and retry in a fresh directory.

### Reproduce the svimmer comparison

The [comparison script](verify_svimmer.py) checks the exact upstream files and seven [fixture files](https://github.com/DecodeGenetics/svimmer/tree/2af9ccf1ac056b9516c25ec4a0121657a9f9ab8e/test). The 0.1 tag predates these public Manta trio fixtures. Only the test inputs come from the later revision. The comparator runs the original 0.1 Python code, then compares complete output bytes, counts, warnings and input integrity. The independent runtime requires 64-bit CPython 3.12 on Linux and pysam. If installation is unavailable, skip the comparison.

```sh
git clone https://github.com/DecodeGenetics/svimmer.git sv-src
git -C sv-src checkout --detach 69b6d1078be2acd4eee76c5a032f44a6085bf2c6
git -C sv-src worktree add --detach ../sv-fixtures 2af9ccf1ac056b9516c25ec4a0121657a9f9ab8e
python3.12 -m venv check-env
check-env/bin/python -m pip install pysam==0.23.3
check-env/bin/python -I -B docs/literature/catalog-20261220/verify_svimmer.py --jar omicsmatic.jar --java /path/to/java --upstream sv-src --fixtures sv-fixtures --out sv-check.json
```

The 58 calls on chr20 in the public trio yielded 39 sites with the default settings. Additional controls cover type aliases, ties, sample standard deviations, thresholds, joins and seeded variants. These comparisons test the site merger. They do not reproduce the restricted UK Biobank discovery calls, genotype results or the original population run.

## Assess sequencing lanes with BamQC

The [R047 supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) identifies deCODE BamQC 1.0.0 and describes removing flagged lanes before merging. Table S24 gives the cutoffs. Use these rules when reproducing this study’s lane decision. Other projects may have different limits.

### Choose a command

```sh
java -jar omicsmatic.jar bamqc counts --input sample.bam --out counters
java -jar omicsmatic.jar bamqc assess --input summary.tsv --out decisions
java -jar omicsmatic.jar bamqc run --input sample.bam --reference genome.fa \
    --bamqualcheck /path/to/BamQC/bamqualcheck --summary-script /path/to/BamQC/bamqc_summary.py \
    --python /path/to/env/bin/python --out full
```

* **counts** computes the first 13 per-lane counters in Java. See [the counter definitions](../../../src/main/java/org/jlinalg/cli/BamQcCounts.java) and `counts.tsv`. The upstream pair count divides the number of primary records by two, rounding down. Lane totals do not establish one-to-one mate identity. Resolve warnings about empty or unbalanced read groups. Counts alone cannot qualify a lane.
* **assess** uses Java to read an existing dense, tab-separated `bamqc_summary.py -t` report with all 57 named columns. Use the original precision. Each sample and lane combination must occur once. Header order can vary. Padded fields and the upstream variable read length marker are supported.
* **run** executes a trusted, user-installed [v1.0.0](https://github.com/DecodeGenetics/BamQC/tree/99e7fee4f9325f960c5df7d980d40149301f4ca3) build and its original summary script. The program reports `dev` even at that tag. Build from the pinned sources below and verify the binary locally. The CLI checks the script digest, records binary, reference and input hashes, and compares all 13 Java counters per lane before accepting the upstream output. Keep `report.bamqc`, `counts.tsv` and `summary.tsv` private. The seed is 1 and the insert histogram limit is 1,000, as in the release defaults. Allow enough memory for the reference and per-lane histograms. Set `--timeout-seconds` for each process if the default hour is insufficient.

For either BAM command supply a complete BGZF BAM with an EOF block, paired reads, a single sample and matching RG tags on every record. Use simple sample and lane identifiers without whitespace. The selected main contigs default to chr1 through chr22. Pass `--chromosomes 1,2,3` or the appropriate comma-separated list for other naming conventions. The selection affects only the counters and histograms which the original restricts to these contigs.

For **run**, provide coordinate-ordered reads and a plain FASTA with the same contig names, order and lengths as the BAM. Use A/C/G/T/N sequences, 8–1,000 base primary reads with complete qualities, balanced nonempty lanes, M alignments with optional internal I/D and terminal S/H, and * for unmapped reads. The [preflight checks](../../../src/main/java/org/jlinalg/cli/BamQcPreflight.java) reject unsupported spans and coverage window boundaries. Supply the integer AS tag for high-quality proper alignments (MAPQ ≥60, both mapped, passing QC, nonduplicate). Retain valid NM tags for mismatch histograms. The tool does not infer missing tags. Preflight checks cannot verify the actual assembly sequence from contig names and lengths. Confirm provenance before interpreting scores.

### Read the decision before merging

Inspect `WARNINGS.md`, `analysis-status.json`, `lanes.tsv` and the 42 checks per lane in `metrics.tsv`. **EXCLUDE** means at least one reported value lies outside an inclusive S24 range. **REVIEW** means a required value is missing and no available value failed. Resolve these missing measurements before merging. **PASS** requires every bounded value to be present and in range. Unbounded columns have no effect on the decision. The command never merges, edits or deletes reads.

The three [upstream flag sets](https://github.com/DecodeGenetics/BamQC/blob/99e7fee4f9325f960c5df7d980d40149301f4ca3/bamqc_summary.py) appear separately. They can disagree with Table S24. For example, the program checks `adapter_8mers` while its cutoff is keyed by `adapter_8_mers`. It uses lowercase `i` for nonzero insertions. The paper assigns uppercase `I` to both this field and mean insert size. Read the metric rows for the cause of a flag. The Java decision applies the published table directly and preserves the upstream flags as supplied.

* **NO_RESULT** indicates a header without lanes. Check the report selection.
* **SKIP3** indicates a missing input, unavailable executable or unavailable SciPy. Restore the indicated files, install privately where allowed, or run either Java command with its own inputs. If the environment prohibits installation, skip the external analysis.
* **FAIL2** indicates invalid input, an incompatible script, a process failure or conflicting output. Check the indicated condition and the original installation in private. Upstream stderr can include read identifiers and is discarded. Retry in a new directory. An existing destination is never overwritten.

### Reproduce the BamQC checks

On Linux with a C++ compiler, make, zlib development files, Git, Python 3.12 and SAMtools, use a private directory. Review the [upstream instructions](https://github.com/DecodeGenetics/BamQC/tree/v1.0.0) before installation. The repository supplies neither these runtimes nor study reads.

```sh
git clone https://github.com/DecodeGenetics/BamQC.git BamQC
git -C BamQC checkout --detach 99e7fee4f9325f960c5df7d980d40149301f4ca3
git clone https://github.com/seqan/seqan.git seqan
git -C seqan checkout --detach af3f84e20f489c7caf89ffc729bf40e6e5dad9e0
mkdir -p libraries/seqan-1.4.2
ln -s ../../seqan/core/include libraries/seqan-1.4.2/include
make -C BamQC -j1
python3.12 -m venv env
env/bin/python -m pip install numpy==1.26.4 scipy==1.13.1
env/bin/python -I -B docs/literature/catalog-20261220/verify_bamqc.py \
    --jar omicsmatic.jar --java /path/to/java --supplement 41586_2025_9272_MOESM1_ESM.docx --out table-check.json
env/bin/python -I -B docs/literature/catalog-20261220/verify_bamqc_run.py \
    --jar omicsmatic.jar --java /path/to/java --upstream BamQC --out run-check.json
```

The [table verifier](verify_bamqc.py) extracts thresholds directly from the linked supplement. The [runtime verifier](verify_bamqc_run.py) checks pinned files and compares the raw report, counters, summary fields and decisions on 5,000 synthetic pairs. Flag order within each upstream set can vary. These tests cover lane QC. The restricted UK Biobank files and population-scale merge remain outside this comparison.

## Check human sample contamination with read_haps

The [R047 methods supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describes an independent paired-read check at deCODE and a second check for samples with intermediate FREEMIX in the main phase. The latter names [revision 763b74e](https://github.com/DecodeGenetics/read_haps/tree/763b74eb5b6feabe60819a03841565b473f49a4d). This Java implementation covers that revision’s default single-CIGAR-operation mode. It requires no external program, FASTA or automatic downloads. The marker panel must be appropriate to your cohort and genome build.

```sh
java -Xmx8g -jar omicsmatic.jar read-haps --input sample.bam --markers reliable.txt \
    --vcf sample.vcf.gz --freemix-percent 1.3 --out sample-check
```

### Prepare one sample

1. Use a coordinate-sorted, indexed paired-end BAM. The default index name is `sample.bam.bai`, then `sample.bai`. Override with `--index`. Verify the BAI belongs to this exact BAM. The tool checks declared sample IDs against the VCF. If the BAM lacks sample metadata, check identity independently.
2. Give one chromosome name and one 1-based position per line in a headerless list. Supply reliable SNPs. Provide a single-sample VCF with matching contigs and coordinates. The Java loader accepts plain and gzip/BGZF text and scans sequentially. Keep positions unique and increasing in each contiguous chromosome block. Allow heap space for the reliable positions and selected markers.
3. At requested SNPs use FORMAT with GT first and integer PL values. For biallelic A/C/G/T SNPs the revision accepts only `0/1` and `0|1`. Reversed calls are omitted. Both homozygote PLs must reach `--phred` (40). Review counts of missing, unsupported and reversed calls. The command preserves the original orientation rule.

### Read the outputs

* `pairs.tsv` shows the marker IDs, counts and whether the pair entered the summary. Parity means both observations support REF or both support ALT. Nonparity means one of each. Error counts observations inconsistent with either arrangement. The default `--qual 30` and `--mapq 30` are inclusive. The original matches opposite-strand proper pairs by read name within `--window 1000` bases. It checks up to 10,000 pending names and collects up to 500 calls per pair. It consults the starting 100-base bin and the next two bins. Use short reads. Overlapping mates can contribute repeated evidence for increasing marker indices. Equal and descending index pairs are skipped.
* **TAIL** means the program printed a pair that had not expired when the chromosome ended. [The source](https://github.com/DecodeGenetics/read_haps/blob/763b74eb5b6feabe60819a03841565b473f49a4d/read_haps.cc) omits those rows from its aggregate. Java marks them `included=false`. Small regions may have no usable denominator.
* `summary.tsv` preserves the eight original fields. ERROR_PAIRS counts pairs supporting both arrangements. DOUBLE_ERROR_PAIR_COUNT requires at least two observations of each arrangement. REL_ERROR_FRACTION averages the per-pair fraction in the error column. NONSENSE_FRACTION counts the proportion of pairs with at least one such error. These two calculations follow the source file. The original uses single-precision accumulation and reports six significant digits. PASS requires DOUBLE_ERROR_FRACTION strictly below `--error 0.002` and strictly more than `--npairs 10000` included pairs. A measured **QC FAIL** can result from the fraction or insufficient pairs. Inspect REASON.
* Optional `--freemix-percent` supplies the other method’s estimate in percent. Give 1.3 for 1.3%. `study.tsv` separates the R047 contamination check from the configurable program verdict. Below 1% the study used the low FREEMIX branch. At exactly 1% the overview includes the boundary and the detailed paragraph excludes it. Resolve **REVIEW_BOUNDARY** against the intended protocol. Above 1% and below 5%, the study required a double-error fraction under 0.2%. Java compares integer counts at that cutoff. Values at or above 5% are marked HIGH_FREEMIX. This optional field does not compute FREEMIX or determine overall study eligibility.

**Read WARNINGS.md and analysis-status.json first.** If no pairs contributed, **NO_RESULT** takes precedence over the original FAIL CONTAMINATION text. The fractions are undefined. Check marker overlap, filtering, depth, panel choice and the tail rows. Do not infer contamination from that row. **SKIP3** requires restoring readable inputs. **FAIL2** requires correcting malformed inputs, sample mismatches or options. Retry with a new directory. Keep sample-level results private.

### Reproduce the read_haps checks

The [comparison script](verify_read_haps.py) builds small synthetic paired-read controls and checks the original report and individual pairs against Java. Tests include read overlap, orientation, quality, window boundaries, strict comparisons, uncounted tail rows, no results and invalid inputs. The paper’s deCODE window text is garbled. The 1,000-base default comes from the named main-phase revision. The comparisons do not reconstruct the study’s restricted samples or validate its population estimates.

For comparison only, use a private Linux directory with Java 21, Python 3.12, SAMtools, bgzip, tabix, a C++ compiler, make and zlib. Review [the original licenses](https://github.com/DecodeGenetics/read_haps/blob/763b74eb5b6feabe60819a03841565b473f49a4d/LICENSE.txt) before using the bundled libraries. Skip this comparison if installation is unavailable. Keep the source scripts and replace the JAR name with your tested build.

```sh
git clone https://github.com/DecodeGenetics/read_haps.git original
git -C original checkout --detach 763b74eb5b6feabe60819a03841565b473f49a4d
for lib in boost htslib seqan
do
  tar -xzf "original/$lib.tgz" -C original
done
make -C original -j1 LDLIBS="-lhts -lboost_iostreams -lz"
python3.12 -I -B docs/literature/catalog-20261220/verify_read_haps.py \
    --jar omicsmatic.jar --java /path/to/java --upstream original --out comparison.json
```

## Demultiplex Sanger reads with bambi

The [R047 supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx), Supplementary Note 3, reports demultiplexing and CRAM conversion at Sanger. The Vanguard phase lists 0.11.1, 0.11.2, 0.12.0 and 0.12.1. The main phase lists 0.12.2, 0.13.1 and 0.14.0. Use the edition for your run. The paper does not give every lane’s flags. The catalog counts bambi once under tested adapters, including its Java decoder.

### Decode an existing file in Java

```sh
java -jar omicsmatic.jar bambi decode --input reads.bam --barcodes tags.tsv \
    --edition 0.14.0 --out decoded
```

Use unplaced, unmapped SAM or BAM. Put each template’s records together, one single read or an R1/R2 pair. Verify read names before running. The streaming check cannot detect the same name repeated in a later group. Each record needs an RG tag with a matching read group. Put ID first and include SM in the header group. Include the BC index on at least one record per template. Repeated values must agree. Supply QT for low-quality masking.

Save the following example as tab-separated text with LF line endings, including the final newline.

```tsv
barcode_sequence	barcode_name	library_name	sample_name	description
ACGT	B1	lib1	sample1	batch1
TGCA	B2	lib2	sample2	batch2
```

Use unique names without spaces or # and reserve 0 for unassigned templates. Supply uppercase A/C/G/T indexes of equal length across samples. For dual indexes, use a hyphen between the two parts and keep each part’s length consistent down the column. Check barcode orientation against BC. Short indexes are rejected. Extra cycles in longer observations can be trimmed. Verify index lengths independently.

The decoder defaults to edition 0.14.0, `--max-no-calls 2 --max-mismatches 1 --min-mismatch-delta 1`. Uppercase N is a no-call and a wildcard. Lowercase n and dot count as no-calls and mismatches. To mask bases at or below Phred 15 add `--convert-low-quality true --max-low-quality-to-convert 15`. An explicit threshold of zero also selects 15.

### Convert an instrument lane with the original software

Install a trusted [Sanger bambi](https://github.com/wtsi-npg/bambi) executable privately where permitted. Check that `bambi --version-only` reports the requested release with its HTSlib version. For the original decoder on an existing BAM add `--engine upstream --executable /path/to/bambi` to the decode example with an explicit `--edition`. For an instrument run use one of the following commands.

```sh
java -jar omicsmatic.jar bambi i2b --intensities RUN/Data/Intensities --lane 1 \
    --edition 0.14.0 --executable /path/to/bambi --out lane-bam
java -jar omicsmatic.jar bambi run --intensities RUN/Data/Intensities --lane 1 \
    --edition 0.14.0 --executable /path/to/bambi --barcodes tags.tsv --out lane-cram
```

Supply a completed run folder with BaseCalls under Intensities, RunInfo.xml and the applicable parameters and configuration files. Use regular files and a fresh output directory outside the run folder. Keep the input unchanged. The run inventory checks file metadata and XML digests. Retain your own checksums of the instrument data. Both commands exclude failed clusters by default. Add `--no-filter true` to retain them. Allow room for the intermediate BAM and final CRAM. The default `--timeout-seconds 86400` applies to each external process.

### Check the results before using them

* `i2b` produces `reads.bam`. Both `run` and `decode` produce unmapped `reads.cram` and `assignments.tsv`. Counts are per template. Read group IDs use the original ID plus # and the barcode name. **Group #0 is unassigned.** Inspect its size, sheet orientation and index quality before accepting a batch.
* **Read WARNINGS.md and analysis-status.json first.** For **SKIP3**, restore missing inputs or install the requested runtime where permitted. Otherwise skip that analysis. For **FAIL2**, check the indicated input, executable version, permissions and private logs, then retry in a new directory. **NO_RESULT** means zero records. Check the lane, filters and input. Keep logs and sample metadata private.

### Reproduce the bambi comparisons

Use a private Linux directory, Java 21, Python 3.12, SAMtools 1.19.2 on PATH and a matching original executable. The first four releases were checked with shared HTSlib 1.9 and the last three with HTSlib 1.19. Substitute the local JAR and executable paths. Repeat for each release with distinct output files.

```sh
python3.12 -I -B docs/literature/catalog-20261220/verify_bambi_i2b.py \
    --java /path/to/java --jar omicsmatic.jar --version 0.14.0 --upstream /path/to/bambi --out i2b.json
python3.12 -I -B docs/literature/catalog-20261220/verify_bambi.py \
    --java /path/to/java --jar omicsmatic.jar --version 0.14.0 --upstream /path/to/bambi --out decode.json
```

The [lane checks](verify_bambi_i2b.py) use synthetic plain and compressed BCL, with and without failed clusters. They compare BAM records and headers excluding invocation paths. The [demultiplexing checks](verify_bambi.py) compare decoded records, read groups and template counts against the original software, including mismatches, ties, dual indexes, masking and error handling. These tests cover the illustrated operations on synthetic inputs. Instrument-specific layouts, restricted participant data and population results remain outside these checks.

## Check chromosome X heterozygosity

Use `gvcf-sexcheck` to apply the diploid ratio rule in [R047 Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) to one sample. The deCODE analysis used about 100,000 chromosome X SNPs from gnomAD with non-Finnish European minor allele frequency above 0.2. The authors describe an in-house script. We did not locate its source or marker list. This independent Java calculation starts with called genotypes. The study does not specify a gnomAD release, exact region mask, handling of missing calls or all details of the denominator. Record those choices for your analysis.

```sh
java -jar omicsmatic.jar gvcf-sexcheck --input sample.vcf.gz --panel chrX.tsv --out sample-x
```

### Prepare the two files

1. Supply a single-sample VCF 4.x with GT first in FORMAT, **including diploid homozygous reference calls**. Check how your [GenotypeGVCFs version](https://gatk.broadinstitute.org/hc/en-us/articles/35967678260379-GenotypeGVCFs) emits nonvariant sites. A variants-only file can inflate the ratio. Raw gVCF reference blocks with `<NON_REF>` or `<*>` on X are rejected. The command does not run GATK.
2. Supply an independent tab-separated panel of biallelic chromosome X SNPs with unique 1-based positions, matching assembly, alleles and strand. Use X or chrX, uppercase bases and the gnomAD NFE **alternate** allele frequency in AF_NFE. Apply your chosen mask, including any pseudoautosomal exclusions, before analysis. The program applies no automatic region mask. Both files accept plain, gzip or BGZF text.

Example panel format, with illustrative coordinates and frequencies only

```tsv
CHROM	POS	REF	ALT	AF_NFE
chrX	3000100	A	G	0.5
chrX	3000200	C	T	0.4
```

### Interpret the result

**Check WARNINGS.md and analysis-status.json first.** Use the reported category only for sample QC. This check cannot establish gender identity or diagnose a chromosome condition. Keep sample outputs private.

* `summary.tsv` counts all panel sites and those with 0.2 < AF_NFE < 0.8. Each eligible site is absent, allele mismatched, filtered, missing, haploid or usable. No absent site becomes a reference call. A matching REF with ALT `.` and diploid reference genotype is usable. FILTER and sample FT accept PASS or `.`. Missing FT is permitted. Partially missing genotypes do not contribute. Duplicate eligible positions in the VCF fail validation.
* For usable diploid calls, divide the heterozygote count by the sum of [expected diploid heterozygosities](https://www.jmp.com/content/dam/jmp/documents/en/support/jmp171/genetics.pdf#page=31), 2p(1−p) per site with p from AF_NFE. A ratio strictly below 0.3 yields MALE and one strictly above 0.7 yields FEMALE. **UNDETERMINED** includes both endpoints. Decisions use exact comparisons before rounding for display. For example, with 20 usable sites at p = 0.5 the expected count is 10. Both 3 and 7 heterozygotes give UNDETERMINED.
* By default `--min-call-rate 1` requires usable calls at every eligible site. The rate is called divided by eligible. The computational floor `--min-sites 1` allows small test cases. **Set a suitable minimum count for your validated panel.** A tiny panel can produce unstable categories. Change the minimum call rate only with a justified missingness policy. These controls are implementation choices.
* **NO_RESULT** suppresses the category if there are no eligible or usable sites or a minimum is missed. Treat any displayed ratio as diagnostic only. Inspect the exclusion counts, assembly, alleles, ploidy and nonvariant site output. **SKIP3** means restore the missing input or panel. **FAIL2** means fix the indicated options or data. Retry in a new directory. Neither error publishes a summary.

### Verify the calculation

Run the [independent rational arithmetic checks](verify_gvcf_sexcheck.py) with Python 3 and Java 21. The synthetic controls include 100,000 sites, both threshold equalities, partial calls, frequency filtering and failure handling. These verify the stated calculation. The original in-house executable, actual marker set and study cohort have not been compared.

```sh
python -I -B docs/literature/catalog-20261220/verify_gvcf_sexcheck.py \
    --jar omicsmatic.jar --java /path/to/java --out comparison.json
```

## Inspect five existing analysis outputs

These five Java operations cover seven paper–tool pairs. They accept completed reports or inputs derived from existing analyses. Each family also has a separate command for an original executable. Review the matching runtime guide if you need that step. No external program, reference database or license is bundled with these commands.

| Paper | Java command | Input and scope | Separate runtime |
| --- | --- | --- | --- |
| P054, P102, P110 | [flye inspect](../flye/NATIVE.md) | Check an assembly report and optionally compare sequence lengths with FASTA | [Flye](../flye/ORIGINAL.md) |
| P102 | [pilon changes](../pilon/NATIVE.md) | Summarize a change file and optionally verify one round against the two FASTA files | [Pilon](../pilon/ORIGINAL.md) |
| P054 | [gtdbtk summarize](../gtdbtk/NATIVE.md) | Summarize classifications or taxonomy from existing reports | [GTDB-Tk](../gtdbtk/ORIGINAL.md) |
| P013 | [centrimo enrich-sites](../centrimo/NATIVE.md) | Test positional enrichment for supplied sites or counts at a fixed score | [CentriMo](../centrimo/ORIGINAL.md) |
| P164 | [winnowmap support](../winnowmap/NATIVE.md) | Count reads spanning specified boundaries from supplied PAF alignments | [Winnowmap](../winnowmap/ORIGINAL.md) |

Use a fresh output directory. **Check the exit code and analysis-status.json before reading tables.** Read WARNINGS.md when present. For **SKIP3** restore missing inputs or supply the required installation where permitted. Otherwise skip that analysis. For **FAIL2** correct the indicated input, options or runtime and retry. A header-only table or zero support can reflect absent observations. See each guide for interpretation.

Run the [packaged checks](verify_public_tools.py) with Python 3.11 or newer and Java 21. The checks compare small synthetic results and confirm that missing inputs skip cleanly. They do not run the separate original software or recreate a study cohort.

```sh
python -I -B docs/literature/catalog-20261220/verify_public_tools.py \
    --jar omicsmatic.jar --java /path/to/java --out tools.json
```

For the December 20 edition, the [backlog](../public-source-backlog-20261220.tsv) now contains only its header. The [publication list](review.json) identifies which entries from the prior edition were published. Earlier editions retain the status at the time of that snapshot. Check an earlier backlog against the corresponding historical Git commit.

## Check PacBio CCS reads and generate Sequel II consensus

[Study R032](https://doi.org/10.1016/j.ajhg.2026.02.006) used CCS 7.0.0 with default parameters for Revio long reads from families. [PacBio describes on-instrument generation](https://ccs.how/faq/bioconda-binary.html) and [the version change](https://ccs.how/changelog). Revio processes the raw reads on the instrument. Use the unaligned CCS BAM it produced. The Java audit requires no installed CCS executable.

```sh
java -jar omicsmatic.jar ccs audit --input movie.hifi_reads.bam --edition 7.0.0 --out revio-audit --no-log --no-config
```

Supply one movie per file with unsplit, unmapped CCS reads. The audit checks the file through its BGZF end marker, the program version, read groups, instrument, movie, unique well identifiers (ZMWs), lengths, accuracy and pass counts. It accepts the supported 7.0.0 and 6.4.0 editions. It reports the number and bases of reads with `rq >= 0.99` at BAM float precision in `summary.tsv`. The other columns include totals over *all* records. This checks the recorded yield and metadata. It cannot establish instrument settings, successful demultiplexing or the identity of a study participant.

For compatible **Sequel II subreads only**, install [PacBio CCS 6.4.0](https://ccs.how/faq/licenses.html) where permitted and pass its executable path. The adapter runs the original software with its defaults and the requested thread count. It checks that each output molecule occurs in the input movie. Successful generation produces `reads.ccs.bam`, `subreads.tsv` and `summary.tsv`. Keep the directory private because reads, file paths and movie names can identify samples.

```sh
java -jar omicsmatic.jar ccs generate --input movie.subreads.bam --edition 6.4.0 --executable /path/to/ccs --threads 1 --out sequel-ccs --no-log --no-config
```

**Read WARNINGS.md and analysis-status.json first.** Use a new directory on every attempt.

- **SKIP3** means the analysis was skipped. Supply a readable BAM and a permitted runtime for generation. A request to generate 7.0.0 reads always skips. Use the instrument output with `ccs audit`.
- **FAIL2** means the analysis failed. Check file integrity, chemistry, supported version, available space and timeout. Restore complete inputs and correct the error before retrying.
- **NO_RESULT** is a completed check with zero HiFi reads. Review yield and accuracy before continuing.

### Reproduce the CCS comparison

Use a new private directory with Java 17 or newer, Python 3.11 or newer, samtools, bgzip and the [standalone Linux binary](https://conda.anaconda.org/bioconda/linux-64/pbccs-6.4.0-h9ee0642_0.tar.bz2) installed. The tested executable SHA-256 was `242bd8b27185ffb6d6528556197d7c4bc04bf9dc3d04149a025f587fd138b9d8`. Set `CCS`, `JAR` and `SCRIPTS` to absolute paths to the executable, OmicsMatic JAR and this directory respectively.

The [Google DeepConsensus v1.2 example](https://github.com/google/deepconsensus/blob/r1.2/docs/quick_start.md) supplies a 1,000-molecule Sequel II input. The [NIST Genome in a Bottle HG002 Revio release](https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/README_HG002-PacBio-Revio.md) supplies independent CCS 7.0.0 output. OmicsMatic modified the National Institute of Standards and Technology data on 2026-12-20 by retaining the original header and first 128 complete records and recompressing with bgzip. No NIST endorsement is implied. Neither control comes from the R032 families.

```sh
set -eu
umask 077
curl -fL 'https://storage.googleapis.com/brain-genomics-public/research/deepconsensus/quickstart/v1.2/n1000.subreads.bam?generation=1676417262178828' -o n1000.subreads.bam
echo '2e6fa5cf6713398837a7db40dd357dc46a84e3a739368893c6203c81af9ba4b8  n1000.subreads.bam' | sha256sum -c -
curl -fL -r 0-8388607 --max-filesize 8388608 'https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/PacBio_HiFi-Revio_20231031/HG002_PacBio-Revio_m84039_230928_213653_s3.hifi_reads.bam' -o revio.prefix
python3 "$SCRIPTS/prepare_ccs.py" revio.prefix revio.bam
"$CCS" --num-threads 1 "$PWD/n1000.subreads.bam" original.ccs.bam
python3 "$SCRIPTS/verify_ccs.py" --java java --jar "$JAR" --ccs "$CCS" --subreads n1000.subreads.bam --original original.ccs.bam --revio revio.bam --out verification.json
```

[Prepare the Revio sample](prepare_ccs.py) checks the prefix and uncompressed subset hashes. The [comparison](verify_ccs.py) independently reads BAM tags and samtools output. It checks the Java summaries, compares generated reads in order including bases, qualities, required SAM fields, read groups and auxiliary tags, and exercises three skips and three failures. Program command lines, compressed bytes and sidecar files are outside the comparison. The Revio control contains 128 HiFi reads spanning 1,895,228 bases. The Sequel II control produced 327 HiFi reads spanning 7,890,823 bases. The standalone report attributed 612 of the 673 filtered molecules to a lack of full passes. Expect yields to vary across movies. To inspect the original filter breakdown or per-well metrics, keep the direct run’s report and metrics files. The adapter retains the consensus BAM, its index when supplied, and the Java summaries.

## Apply the R047 main-phase sequencing checks

Use `seven-bridges-qc` for local sample decisions from measured metrics. The [Nature supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx), Supplementary Note 3, describes the Sanger main-phase workflow. This independent Java implementation starts after CRAM checking, alignment and metric collection. It neither computes the underlying measurements nor runs the cloud workflow.

**Hosted execution stays pending.** The authors used the Seven Bridges platform, [Python API client](https://github.com/sbg/sevenbridges-python) and [RHEO automation](https://docs.sevenbridges.com/docs/automation-glossary). Skip hosted processing without an authorized deployment, project inputs and independently validated workflow. This command uses no API, credentials or cloud compute. It does not establish which service evaluated each criterion.

```sh
java -jar omicsmatic.jar seven-bridges-qc --input metrics.tsv --out new-qc --no-log --no-config
```

Use a UTF-8 TSV with this exact header, one row per sample and **fractions from 0 to 1**. The example uses synthetic identifiers.

```tsv
sample	freemix	double_error_fraction	coverage_15x	proper_pairs	min_length	nrd
A01	0.01	1/501	0.95	0.96	101	0.019
A02	0.007	-	0.94	0.99	151	-
A03	0.025	-	0.99	0.97	151	-
A04	0.049	1/500	0.99	0.97	151	-
```

Identifiers must start with an ASCII letter, digit or underscore. Later characters can also include dots, colons and hyphens. The limit is 256 characters. Supply the full precision of each measured value. Use `-` for an unavailable double-error fraction or NRD only. Keep input, output and manifests private.

| Field | Rule applied |
| --- | --- |
| `freemix` | Below 0.01 passes contamination QC. At or above 0.05 fails. Values in between, including 0.01, require the double-error fraction. Convert percent to a fraction first. |
| `double_error_fraction` | When required, pass only below 0.002. Prefer the exact `DOUBLE_ERROR_PAIR_COUNT/SNP_PAIRS` from [read_haps](#check-human-sample-contamination-with-read_haps) using a positive denominator. Supply `-` if no usable pairs exist. |
| `coverage_15x` | At least 0.95 of autosomal bases must have depth of at least 15. Upstream coverage excludes duplicates, adapter and soft-clipped bases and overlapping mate bases. |
| `proper_pairs` | More than 0.95 of mapped read pairs must have the expected orientation and separation. |
| `min_length` | The shortest read must exceed 100 bases. Enter an integer. |
| `nrd` | The phase 3 identity check requires non-reference discordance below 0.02 against the corresponding array genotypes. Supply `-` until available. |

**Check the 1% boundary.** The main-phase overview in paragraph 2278 explicitly includes 1% in the interval requiring a double-error check before advancement. The later phase 3 description in paragraph 2292 says above 1%. This command follows paragraph 2278 and warns about the difference. Confirm that choice for your protocol. The separate `read_haps` command uses `--freemix-percent` and flags that boundary for review.

Read `decisions.tsv` for per-sample results and `summary.tsv` for totals. A successful process can include failed sample checks.

- A01 receives **PROCEED** and passes identity. A missing NRD after PROCEED yields **MISSING**. Supply the array comparison before treating identity as verified.
- A02 receives **TOP_UP** because only coverage fails. Recalculate all metrics on the merged alignments after additional sequencing.
- A03 receives **HOLD** because a required double-error measurement is missing. Supply that measurement before deciding whether the sample needs more coverage.
- A04 receives **FAIL** because 1/500 equals the cutoff. A definite contamination, pairing or length failure overrides low coverage and missing measurements. Identity stays **NOT_REACHED** unless phase 2 passes.

**Check WARNINGS.md and analysis-status.json.** SKIP3 requires a readable input. FAIL2 requires fixing the reported field, header, duplicate ID or premature NRD and retrying with a fresh output path. A header without data returns NO_RESULT. The handling of missing values, inconsistent rows and duplicate IDs is a local safeguard.

Run the [independent rational checks](verify_seven_bridges_qc.py) with Python 3.11 or newer. The test uses synthetic combinations, including unreduced counts and values just either side of the cutoffs. It requires no participant records.

```sh
python3 verify_seven_bridges_qc.py --java java --jar /path/to/omicsmatic.jar --out new-check.json
```

## Basecall and align R10.4.1 reads with Dorado

In [P110](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695648/), Romero Charria and colleagues measured adenine methylation using Dorado 0.7.2 for the two *Naegleria gruberi* R10.4.1 samples. Their [analysis script](https://github.com/AlexdeMendoza/6mA_evolution/blob/ad590e30901542609b2385eede10c1da505a85a3/Scripts/6mA_evolution_script.R) selects SUP and 6mA and supplies a reference for alignment. Their older R9.4.1 analysis uses Guppy with a Rerio model. Those inputs require a different workflow.

### Supply a permitted installation

Use a separate [Dorado 0.7.2 installation](https://github.com/nanoporetech/dorado/tree/v0.7.2) under the [applicable ONT terms](https://github.com/nanoporetech/dorado/blob/v0.7.2/LICENCE.txt). OmicsMatic does not distribute or install it. If installation is unavailable or prohibited, skip basecalling. The installed models are read locally and their contents are checked before and after use.

The study did not specify model revisions. The adapter pins the following pair from the [0.7.2 model list](https://github.com/nanoporetech/dorado/blob/v0.7.2/dorado/models/models.cpp). Place the unpacked directories with these exact names under a common directory. Do not edit the tensors or configuration. Keep the directory path free of commas.

| Model directory | Official archive SHA-256 |
| --- | --- |
| [dna_r10.4.1_e8.2_400bps_sup@v5.0.0](https://cdn.oxfordnanoportal.com/software/analysis/dorado/dna_r10.4.1_e8.2_400bps_sup@v5.0.0.zip) | `cbc7fa906cdfbbcaf5bf6d5dc0a20a63fa83e6ebefdd3aeda70724c47ca9f966` |
| [dna_r10.4.1_e8.2_400bps_sup@v5.0.0_6mA@v1](https://cdn.oxfordnanoportal.com/software/analysis/dorado/dna_r10.4.1_e8.2_400bps_sup@v5.0.0_6mA@v1.zip) | `01755ea73e722f6f7fe4e0bee1060c9cc1c62f0f9e8a5ebd762385691d1564cf` |

### Run the command

Check that the signal was acquired using compatible R10.4.1 E8.2 400 bps DNA chemistry at 5 kHz. Use a single `.pod5` or a flat directory containing only the POD5 files for that sample. Use an uncompressed DNA FASTA with unique contig names. Keep the output outside the input directory. The commands below assume that `DORADO`, `MODELS`, `FASTA`, `JAR` and `SCRIPTS` are absolute paths to the executable, model root, reference, OmicsMatic JAR and this catalog directory.

```sh
java -jar "$JAR" dorado 6ma --input sample.pod5 --fasta "$FASTA" --executable "$DORADO" --models "$MODELS" --out dorado-result --no-config --no-log
```

The CPU default uses batch size 1. Larger inputs can take substantial time and memory. Adjust `--timeout-seconds` from its default of 86400 when appropriate. A compatible GPU can be selected with `--device cuda:0`. The published checks exercise the CPU path. Protect input and output files, which may contain sample identifiers, reads and paths.

**Review WARNINGS.md and analysis-status.json before using calls.bam.**

- **SKIP3** means an input, runtime or model installation is missing or inaccessible. Restore the missing prerequisite where permitted.
- **FAIL2** means validation or execution failed. Verify the version, model files, POD5 integrity, reference, device, permissions and available space. Retry with a new output directory. Failed runs leave no result BAM.
- **NO_RESULT** means no primary record mapped, or no primary modification entry was emitted. Check the reference, signal and chemistry. This outcome cannot establish absence of methylation.

`summary.tsv` counts all alignment records. The remaining columns count primary records only, including unmapped reads. `mapped_primary` gives the number mapped. `primary_bases` and `adenines` refer to the original strand. `calls` counts the positions emitted in the A+a modification group. `ml_sum` sums their unsigned ML byte values for checking reproducibility. These totals do not measure the fraction of methylated sites. The adapter checks the original program and model metadata, read groups, alignment dictionary, sequence lengths, MM offsets, ML probabilities and BAM integrity. Sort and index the output before using Modkit. P110 applied its 0.995 threshold during downstream pileup.

### Reproduce the comparison on study data

The [study archive](https://www.ebi.ac.uk/biostudies/studies/S-BSST1363) supplies two large POD5 archives. Use Python 3.11 or newer with `pod5==0.3.49` for [subsetting](prepare_dorado.py). The public reference comes from the [tagged genome directory](https://github.com/AlexdeMendoza/6mA_evolution/tree/ad590e30901542609b2385eede10c1da505a85a3/Genomes). Decompress `Naegleria_gruberi.medakaRagTag.genome.fasta.gz` to FASTA. Its uncompressed SHA-256 is `2de997d844eadc0ffc99cc14598bdcfbff6ec929ba1d02da36a1244d545f4695`.

| Archive | First POD5 member used |
| --- | --- |
| Ngru_23.pod5.tar.gz | `pod5/PAU40729_904a17bf_5e70a39f_3.pod5` |
| Ngru_30.pod5.tar.gz | `pod5/PAU40729_6cc159c0_ddca6c05_1.pod5` |

Repeat in a fresh directory for each extracted member, setting `MEMBER` to its path. Use the first 12 reads in file order with no filtering. The writer verifies the selected signals and metadata after reading them back. A rewritten POD5 may have a different file UUID. Compare `signal_sha256` across extractions.

```sh
set -eu
umask 077
python3 "$SCRIPTS/prepare_dorado.py" --input "$MEMBER" --out sample.pod5 --count 12
SIGNAL="$PWD/sample.pod5"
( cd "$MODELS" && "$DORADO" basecaller sup,6mA "$SIGNAL" --reference "$FASTA" --device cpu --batchsize 1 ) > original.bam
python3 "$SCRIPTS/verify_dorado.py" --java java --jar "$JAR" --input "$SIGNAL" --fasta "$FASTA" --models "$MODELS" --executable "$DORADO" --original original.bam --out comparison.json
```

The [verifier](verify_dorado.py) compares the study selector to the adapter's pinned model paths. An [independent BAM reader](dorado_oracle.py) compares reference dictionaries, read groups and every alignment including sequence, qualities and all tags. It ignores worker-dependent record order, compression and command-line headers. Repeated records retain their multiplicity. The checks also exercise missing inputs, incorrect versions, damaged data and model failures. They cover a small signal subset and exclude whole-sample pileup and biological replication.

## Review P042 somatic evidence per caller

For completed tumour/normal VCFs, use the [paired Mutect2 and Strelka2 comparison](../caller-comparison.md). It preserves original filters, separates shared and single-caller alleles and identifies missing evidence. The independent SEQC2 check covered 2,869,818 rows. CancerVision remains pending.

[Kim and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) used CancerVision for whole-genome analysis of breast cancers. In *Genomic analysis and interpretation*, they list five cutoffs for somatic SNVs and short indels after calling with Mutect2 (GATK 4.0) and Strelka2 (2.9.10).

**Check the direction of the tumour VAF filter before use.** P042 reports an upper limit of 5%. The local Java audit applies all five limits inclusively, using exact decimal values. A PASS means the supplied row satisfies these reported tests. It does not establish clinical significance or validate a somatic call.

**CancerVision execution remains skipped.** This operation starts from supplied measurements. It leaves alignment, caller execution, cross-caller reconciliation and interpretation to a separate workflow. The paper does not define the mapping quality statistic or the panel frequency estimator. Supply the documented measurement or enter a dash. Avoid substituting a VCF quality field, an allele depth fraction, panel membership or a transformed population frequency without evidence of equivalence.

| Input | Required meaning | PASS |
| --- | --- | --- |
| `tumor_alt` | Tumour reads supporting the allele | ≥ 2 |
| `normal_alt` | Matched-normal reads supporting it | ≤ 1 |
| `mq` | Reported mapping quality, 0 through 255 | ≥ 15 |
| `tumor_vaf` | Tumour variant allele fraction | ≤ 0.05 |
| `panel_af` | Population allele frequency in the panel of normals | ≤ 0.01 |

Create a UTF-8 tab-separated file with the exact header below. Use de-identified pair and allele IDs without whitespace. Identify the same allele consistently across callers. Rows must be unique by pair, allele and caller. Use `Mutect2` or `Strelka2` exactly. Give read counts as nonnegative integers, fractions from 0 to 1 and a single `-` for any missing measurement. Keep participant data and outputs private.

```tsv
pair	allele	caller	tumor_alt	normal_alt	mq	tumor_vaf	panel_af
A01	v1	Mutect2	2	1	15	0.05	0.01
A01	v1	Strelka2	3	0	30	0.050000000000000001	0.001
A02	v2	Mutect2	4	1	25	0.01	-
A03	v3	Strelka2	1	0	-	0.04	0.003
```

```sh
java -jar omicsmatic.jar p042-somatic-qc --input evidence.tsv --out new-audit --no-log --no-config
```

Check `WARNINGS.md` and `analysis-status.json` before using the output. Read the five checks and overall decision in `decisions.tsv`. `summary.tsv` counts rows, so two callers reporting an allele contribute twice. All input rows and their original values are retained on success.

- A01 passes for Mutect2 at every cutoff. The Strelka2 value just above 0.05 fails.
- A02 is **UNASSESSABLE**. Supply the missing panel measurement to resolve it.
- A03 fails on the tumour count. Its missing mapping quality remains visible in the individual check. A known failure takes precedence over unresolved checks. This is a local rule for incomplete input.

**SKIP3** requires a readable input. **FAIL2** indicates an invalid field, duplicate key or processing error. Fix the cause and retry with a fresh output directory. **NO_RESULT** means the table has a header and no rows. A completed process can include failed or incomplete evidence.

The [independent verifier](verify_p042_somatic_qc.py) uses synthetic evidence and Python decimal comparisons. Run from this directory using Python 3.11 or newer. No patient records are required.

```sh
python3 verify_p042_somatic_qc.py --java java --jar /path/to/omicsmatic.jar --out p042-check.json
```

## Calculate R006 exome mutation burden

The [AML study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) divides the number of somatic variants passing MuTect2 filters by the captured and sequenced exome size in megabases. See [supplementary methods, PDF page 11](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=11). This Java calculation starts with the filtered VCF. It does not run Churchill or apply additional curation. The separate [SNV screen](../clone-tracking.md) applies other criteria and would change the numerator.

**Supply one tumour or matched pair per VCF.** Use the full filtered small-variant VCF for that analysis and its measured captured and sequenced size. A pooled call set can mix different tumours. The command counts sites or alleles at file level without inspecting genotypes. It cannot separate samples. Keep source files, manifests and outputs private.

```sh
java -jar omicsmatic.jar exome-tmb --input filtered.vcf.gz --targets measured.bed --unit record --out by-record --no-log --no-config
java -jar omicsmatic.jar exome-tmb --input filtered.vcf.gz --targets measured.bed --unit allele --out by-allele --no-log --no-config
```

Replace `--targets measured.bed` with `--bases N` if the measured size in bases is known. Give exactly one denominator. Confirm the assembly, sample and sequenced footprint before use. A nominal kit size can give a different result. BED input uses zero-based, half-open coordinates with at least three tab-separated fields. Overlapping, duplicate and adjacent intervals count only once. Chromosome names must match literally. VCF and BED inputs accept plain UTF-8 or gzip.

**Choose the counting unit explicitly.** R006 does not specify how multiallelic records were counted.

- `record` counts each record marked PASS once. This matches the project’s MuTect2 record summary.
- `allele` counts each passing alternate allele on a PASS record. For multiallelic sites it needs the pipe-separated `AS_FilterStatus` entries in ALT order. [GATK 4.7 uses SITE](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/walkers/mutect/filtering/Mutect2FilteringEngine.java#L211-L226) for an allele that survived allele-level filtering. The reader also accepts an explicit PASS. A failing site contributes zero even when an allele says SITE. For a biallelic PASS without an allele-specific field the single ALT counts once.

Use VCF 4.x, one block per contig in coordinate order, with literal DNA alleles. A dot in FILTER means unassessed. Finish filtering upstream. Duplicate alleles at a position, symbolic alleles and inconsistent filter arrays require review. The command does not normalize variants. Review equivalent representations in advance.

**Read WARNINGS.md and analysis-status.json before using results.** The summary reports both counts when available. It divides the selected count by the measured size in Mb, rounding to 12 decimal places with half ties up. For example, four passing records containing six passing alleles over two million measured bases give 2 or 3 variants per Mb. Use `records.tsv` to check each contribution.

- **CHECK TARGETS** means a PASS position is outside the BED. The BED determines the denominator only. Check coordinates and scope before comparing results. Off-target counts use the one-based POS anchor, including for indels. They are NA with `--bases`.
- **UNRESOLVED** means a multiallelic PASS lacks allele-level evidence. Record counting still works with an NA allele total. Restore per-allele evidence before requesting allele counting.
- **SKIP3** requires readable inputs. **FAIL2** requires correcting data or options and using a fresh result directory. Failed analyses retain no partial tables.
- **NO_RESULT** indicates a header without records and gives no rate. When all supplied records failed the filters, the rate is zero. Verify the upstream run in either case.

### Reproduce the control comparisons

Run [the offline verifier](verify_exome_tmb.py) in this directory from a complete checkout, using Python 3.11 or newer. It checks the project’s original GATK mitochondrial VCF as a parsing control, a synthetic 4,096-record VCF, overlapping intervals, simultaneous filters, missing evidence and invalid inputs.

```sh
python3 verify_exome_tmb.py --java java --jar /path/to/omicsmatic.jar --out new-check.json
```

For a second check, download [NA12878.vcf and its .stats file](https://github.com/broadinstitute/gatk/tree/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/test/resources/org/broadinstitute/hellbender/tools/mutect/filtering) and use the GRCh37 assembly for this fixture. The study used GRCh38. Set `GATK_JAR` to the unmodified local JAR from [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0). If it is unavailable or installation is prohibited, skip this upstream comparison. The measurement command itself only needs Java and supplied data.

```sh
set -eu
umask 077
ref=gs://gcp-public-data--broad-references/hg19/v0/Homo_sapiens_assembly19
gcloud storage cp "$ref.fasta#1575676516091053" ./Homo_sapiens_assembly19.fasta
gcloud storage cp "$ref.fasta.fai#1575676515993281" ./Homo_sapiens_assembly19.fasta.fai
gcloud storage cp "$ref.dict#1575676515936444" ./Homo_sapiens_assembly19.dict
java -Xmx2g -jar "$GATK_JAR" FilterMutectCalls -R Homo_sapiens_assembly19.fasta -V NA12878.vcf --stats NA12878.vcf.stats -O filtered.vcf
python3 verify_exome_tmb_paired.py --java java --jar /path/to/omicsmatic.jar --unfiltered NA12878.vcf --filtered filtered.vcf --out paired-check.json
```

The [paired verifier](verify_exome_tmb_paired.py) compares every site against the original input and every decision against the filtered output. The paired control retained 29 of 2,337 records in this GATK run. All 29 were biallelic. A synthetic one-megabase denominator isolates count arithmetic. No participant-level burden or original cohort result was validated.

## Manage a Seven Bridges task with the Python client

The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) used the Python client to orchestrate data processing. Supplementary Note 3 describes the European deployment in Vanguard and adds RHEO automation in the main phase. The [authors’ workflow tables](https://github.com/UKBseq500k-methods/sb-ukb-tables/tree/f1a94561243e550e862b991a7500335074245679) list tool settings. The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) points to functionally equivalent [WGS](https://igor.sbgenomics.com/public/apps/admin/sbg-public-data/functional-equivalence-wgs-cwl1-0), [preprocessing](https://igor.sbgenomics.com/public/apps/admin/sbg-public-data/gatk-pre-processing-for-variant-discovery-4-2-0-0) and [germline calling](https://igor.sbgenomics.com/public/apps/admin/sbg-public-data/gatk-generic-germline-short-variant-per-sample-calling-4-2-0-0) apps. These links do not establish the exact historical deployments, revisions or input ports.

**Skip hosted processing without authorization.** Use `sb-task rheo-validate` to check a private request and package or schema export locally in Java. Review unsupported types and defaults before any API call. The [RHEO client operations](../sevenbridges-rheo.md) check package identity, submit one authorized automation, read its status and fingerprint its state. They use the vendor client and an existing code package. The private development kit, hosted execution and original UK Biobank automation remain unverified.

The `sb-task` command uses the original [sevenbridges-python](https://docs.sevenbridges.com/docs/api-python-library) client. Version 2.11.2 was selected for testing because the paper omits the client release. The checks used an isolated HTTPS server, synthetic identifiers and a dummy token. They cover the client’s requests and response handling. They do not establish access to any deployment, sequencing results, workflow equivalence or billing.

### Prepare a permitted environment

Use a separate Python environment with [sevenbridges-python 2.11.2](https://pypi.org/project/sevenbridges-python/2.11.2/). If installation is allowed, run the command below using that environment’s Python executable. If installation is prohibited or credentials are unavailable, skip the analysis.

```sh
"$PYTHON" -m pip install sevenbridges-python==2.11.2
```

Set `PYTHON` and `JAR` to absolute paths. For hosted tasks, supply your own EU project authorization via the private `SB_AUTH_TOKEN` environment variable. Keep credentials out of command arguments, input JSON, logs and version control. The driver uses the [EU API](https://docs.sevenbridges.com/docs/the-api) only. It makes no file uploads. Keep private identifiers, data and reports in an approved location.

### Create and review a draft

Prepare a UTF-8 JSON object of at most 2 MiB. Replace all example values with your deployed project's exact IDs, app revision, port names and platform file IDs. The following example uses synthetic names. Do not assume these ports exist in any public workflow.

```json
{
  "project": "test/study",
  "app": "test/study/alignment/17",
  "name": "alignment-check",
  "inputs": {"cram": {"class": "File", "path": "5f12345678000000abcd0123"}}
}
```

**This command creates a remote draft.** Run it only when authorized to modify the project. It does not start the analysis.

```sh
java -jar "$JAR" sb-task draft --input draft.json --python "$PYTHON" --live eu --allow create-draft --out draft-result --no-log --no-config
```

Verify the draft on the platform, including inputs, permissions, resource limits, cost and destination. Use the identifier in `task.tsv` for a second file, `task.json`. Keep project and app revision identical. Replace this synthetic task UUID.

```json
{"project":"test/study","app":"test/study/alignment/17","task":"12cbe17b-0efe-44ef-a130-9ff3fa72643a"}
```

Check status with a single read. Use a fresh output folder for each check.

```sh
java -jar "$JAR" sb-task status --input task.json --python "$PYTHON" --live eu --out status-result --no-log --no-config
```

**Starting a task may incur compute and storage charges.** Only an authorized operator should run this command. It checks the task identity and revision and requires a DRAFT without reported validation errors before requesting a single run with batching disabled.

```sh
java -jar "$JAR" sb-task start --input task.json --python "$PYTHON" --live eu --allow start-task --out start-result --no-log --no-config
```

### Check results before proceeding

- Read `WARNINGS.md` and `analysis-status.json`. Command completion describes the API operation. The separate `status` column of `task.tsv` gives the remote task state. Inspect any errors and verify platform results before use. A queued or running job still needs a later status check.
- **SKIP3** means a prerequisite is missing or the installed client version is unsupported. Supply the indicated input, environment or credential where permitted.
- **FAIL2** indicates a bad request, task identity or state mismatch, HTTP issue or other failure. Check access, the deployed workflow and the platform task list before any retry. A remote change can succeed even if its response is lost. The bridge disables redirects and automatic retries.

**Do not retry a start during a transition.** A start can return `CREATING` before the task enters the queue. If status shows `CREATING` or `ABORTING`, check again later. Only a validated `DRAFT` can be started.

Run the [local verifier](verify_sb_task.py) from this directory using Python 3.11 or newer with OpenSSL on PATH, or supply `--openssl PATH`. It creates an ephemeral certificate and a loopback-only HTTPS server. The verification command never needs a platform token. Reserve `--test-port` and `--test-ca` for synthetic requests.

```sh
python3 verify_sb_task.py --java java --jar "$JAR" --python "$PYTHON" --out new-client-check.json
```

## Call variants from two human haplotype assemblies

**The R047 command remains unknown.** The [UK Biobank study](https://doi.org/10.1038/s41586-025-09272-9) lists Dipcall 0.1 in the [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx). Its code availability statement does not specify a command or a pair of assemblies. The [earlier cohort study](https://www.nature.com/articles/s41586-022-04965-x) describes assembly-based structural variant inference. The test below qualifies the original software on human autosomal controls. It does not reproduce either cohort’s analysis.

### Install only in a permitted environment

Use a trusted x86-64 Linux machine with Java 17 or later, GNU make, Perl, Bash, gzip and standard utilities in `/usr/bin`. Supply the unmodified [Dipcall 0.1 kit](https://github.com/lh3/dipcall/releases/tag/v0.1). The adapter hashes all eight required runtime files and rejects other versions. See the [authors’ instructions](https://github.com/lh3/dipcall/tree/v0.1) and [method](https://pubmed.ncbi.nlm.nih.gov/30013044/). When downloads are allowed, use an empty private directory.

```sh
curl -fL -o dipcall-0.1_x64-linux.tar.bz2 https://github.com/lh3/dipcall/releases/download/v0.1/dipcall-0.1_x64-linux.tar.bz2
echo 'be054fccc2d0764d8cfcdf7143ee608937aafe92692f8ea91f98d9f784852503  dipcall-0.1_x64-linux.tar.bz2' | sha256sum -c - &&
  tar -xjf dipcall-0.1_x64-linux.tar.bz2
```

### Run and interpret

Supply three distinct, uncompressed FASTA files with A, C, G, T or N bases. Use autosomal reference IDs 1 through 22 or chr1 through chr22. Supply phased assembly contigs in paternal then maternal order. Reversing the inputs reverses phase. Omit sex chromosomes. This operation does not implement PAR handling. Provide sufficient space for intermediate alignments. The adapter runs the kit’s samtools indexer, generates a workflow with `run-dipcall -t 1` and runs one make job at a time. The original sorting steps have their own thread settings.

```sh
java -jar "$JAR" dipcall --kit dipcall.kit --reference autosomes.fa \
  --paternal paternal.fa --maternal maternal.fa --out new-calls --no-log --no-config
```

**Check WARNINGS.md and analysis-status.json first.** Keep the inputs, manifest, logs and results private. Read `calls.dip.bed` as zero-based, half-open intervals. Inspect these intervals and variant filters before interpreting `calls.dip.vcf.gz`. The adapter preserves the original VCF records, including the kit’s sample label. **Dipcall 0.1 assigns QUAL 30 to every call.** This constant does not estimate confidence. Check GAP and HET filters alongside missing alleles. See the [original VCF conversion](https://github.com/lh3/dipcall/blob/v0.1/dipcall-aux.js).

- **SKIP3** indicates a missing prerequisite. Supply the original kit and readable inputs on an authorized Linux host. If installation is prohibited, skip the analysis.
- **FAIL2** indicates an invalid request, incompatible kit, failed workflow or unusable output. Check `dipcall.log` when present, verify assembly lengths and reference names, and retry in a fresh directory. No diploid coverage fails validation.
- **NO_RESULT** means the kit reported diploid intervals and no VCF records. Verify the assemblies and covered bases before interpreting this result.

### Compare with a direct run

Use Python 3.11 or newer on Linux. The [verifier](verify_dipcall.py) compares BED and decompressed VCF bytes with the original workflow. It checks phased substitutions, an 83-base deletion, a no-change pair, missing and invalid kits, repeated inputs and output protection.

```sh
python3 verify_dipcall.py --java java --jar "$JAR" --kit dipcall.kit --out new-comparison.json
```

The default control is synthetic. To repeat the public reference check, add `--reference chr22-control.fa` with one FASTA record named `chr22` for GRCh38 chr22 positions 30,000,001 through 30,200,000 inclusive. Control variants are synthetic. Their positions are relative to that slice.

## Score supplied candidates and check P144 spectra

[Human MS2 fragments](../human-fragments.md) checks MSFragger TSVs and scores supplied human candidates against centroided spectra in Java. Inspect the withheld candidates and score differences. The three original licensed searches remain pending.

[MaxLFQ profiles](../maxlfq.md) quantify linear peptide signals. Check disconnected samples and the reported differences from released intensities. The P029 SAINTq entry preserves the historical spelling “maxLFQ”. The article says “maxLGQ”, leaving the actual algorithm uncertain. The separate P168 iq workflow and all MaxQuant statuses remain unchanged.

[Andromeda calculations](../andromeda.md) cover the 2011 probability score for supplied rank counts. The P144 export check recalculates annotated fragment masses and compares two interpretations of the candidate order. Preserve unresolved ions and score discrepancies. Licensed MaxQuant and MSFragger searches remain skipped.

## Find Isabl analyses and schedule local Mondrian jobs

[Isabl instructions and P011 comparison](ISABL.md) cover read-only analysis lookup and dependency checks for local Mondrian jobs. The four-library comparison uses public measurements with synthetic Isabl records. Original hosted execution remains unverified. Use your own approved service and private credentials for live lookups. If an input, permission or runtime is missing, review the warning and leave the affected job skipped.

## Analyze archived ABI expression exports

**P040 used ABI SDS 1.5.1. Its original Cq calls remain unverified.** The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) names ACTB and HPRT1 in Methods, Quantitative PCR. The [authors’ response on page 14](https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/41586_2026_10954_MOESM5_ESM.pdf#page=14) describes a geometric mean of the two Ct values. We found no per-sample Cq table in the [source data and supplementary workbooks](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) we examined. The Java commands below address three separate data types. Choose the one matching your data. No vendor installation is required.

### Compare detectors in a completed SDS 2.3 RQ study

```sh
java -jar "$JAR" abi-sds results --input SDS_sample.txt --out rq --no-config --no-log
```

Use a plain or gzip SDS 2.3 RQ Results 1.2 text export with its original metadata, 30-column header and plate QC footer. Inspect `wells.tsv` and `summary.tsv` first. **Review flagged wells before using the means.** Within each plate, sample, detector and task, `delta-ct.tsv` uses every non-omitted numeric Ct, including flagged calls. Omitted wells are counted separately, then undetermined calls among the remaining wells. No missing Ct is imputed.

For each target the calculation subtracts the mean of the single measured endogenous control detector from the target mean. If either mean is missing or multiple measured controls exist, the comparison is unavailable. With at least two measurements per group the reported standard error is the square root of the sum of each group's sample variance divided by its count. This describes the independent well measurements in the export. Biological replication and between-sample inference require separate information.

The [HTqPCR example from Dvinge and Bertone](https://github.com/bioc/HTqPCR/blob/67758db5ea7667c219f61355a6d93e4a0f935a2a/inst/exData/SDS_sample.txt) has 384 wells, including 353 numeric calls, 31 undetermined calls and 65 flags. The 180 comparable target means after control subtraction agreed with the saved ΔCt within 0.0000033 cycles. All 169 standard errors with complete replicates agreed within 0.000001 cycles. Eleven single-call targets have no estimated standard error. For ten targets with no measured Ct, the saved ΔCt is consistent with substitution of cycle 40. Java reports `NO_CT` and `NA` for those comparisons.

### Estimate crossings from a 7500 Software v2.3 RQ export

Supply the original EDS and a matching UTF-8 TSV with the exact header `sample_id`, `well`, `detector`, `threshold` in tab-separated order. Use the positive threshold recorded independently for each trace. Match sample and detector names exactly, including case. Plate coordinates range from A1 to H12. The optional [XLS helper](export_abi_thresholds.py) reads the matching Results sheet using Python 3 and xlrd 2.0.2. It reads no reported Ct cells.

```sh
python3 -B export_abi_thresholds.py --xls wang1.xls --out thresholds.tsv
java -jar "$JAR" abi-sds curves --eds wang1.eds --thresholds thresholds.tsv --out curves --no-config --no-log
```

**If installation is prohibited, skip the XLS helper.** Use an independently supplied threshold table or skip the curve comparison. In a permitted Python environment run `python3 -m pip install xlrd==2.0.2` if needed. For a unique sustained crossing between positive Delta Rn values a and b at cycles i and i+1, the estimate is `i + log(threshold/a)/log(b/a)`. Check the status of every trace in `curves.tsv`. Ambiguous or missing crossings have no estimate. The calculation starts with exported baseline-corrected measurements. It neither estimates the baseline nor selects a threshold. Reported Ct is retained separately.

[Wang’s dataset](https://doi.org/10.6084/m9.figshare.32706510.v1) includes three EDS/XLS pairs. Each trace matched one threshold and one recorded Ct. The differences below quantify the independent calculation on these files only. Use the original reported calls for instrument-specific results.

| Saved pair | Wells | Median absolute difference in cycles | Maximum |
| --- | ---: | ---: | ---: |
| [wang1.eds](https://ndownloader.figshare.com/files/65629542) · [wang1.xls](https://ndownloader.figshare.com/files/65629548) | 21 | 0.04290 | 0.10923 |
| [wang2.eds](https://ndownloader.figshare.com/files/65629566) · [wang2.xls](https://ndownloader.figshare.com/files/65629569) | 34 | 0.03412 | 0.08878 |
| [wang3.eds](https://ndownloader.figshare.com/files/65629578) · [wang3.xls](https://ndownloader.figshare.com/files/65629587) | 36 | 0.02984 | 0.08719 |

### Summarize supplied reference Cq values

Use plain or gzip UTF-8 tab-separated data with the exact columns `sample_id`, `ACTB`, `HPRT1` and optionally `PLA2G2D`. Supply one positive, measured Cq per assay per sample after QC. Resolve replicates before creating this table. Keep individual measurements private.

```sh
java -jar "$JAR" abi-sds references --input measured.tsv --out ref --no-log --no-config
```

`references.tsv` contains the geometric mean of the two reference Cq values for each sample. `cycles.tsv` preserves the individual measurements. For [geNorm](../../../src/main/java/org/jlinalg/cli/GeNormFamily.java), use **cycles.tsv** and supply independent amplification factors, the list of reference IDs and calibrator IDs. The raw geometric mean alone cannot establish expression fold change.

```sh
java -jar "$JAR" genorm normalize --input ref/cycles.tsv --scale cq --references fixed-ids.txt --efficiencies amplification.tsv --calibrators controls.txt --control-mean geometric --out normalized --no-log --no-config
```

The reference summary matched a direct calculation for six biopsies in [De Spiegelaere et al. S1](https://doi.org/10.1371/journal.pone.0122515.s003). The geNorm example in the verifier uses a separate synthetic two-sample comparison with explicit efficiencies and a known target fold change of 4.225. Neither comparison supplies the missing P040 sample measurements.

**Check stderr, WARNINGS.md and analysis-status.json.** On SKIP3 supply the named file or leave the analysis skipped. On FAIL2 verify export version, file integrity, labels and plate identity before retrying with a new output directory. NO_RESULT means no usable measurements were available for that mode. A completed import can still have individual targets with no valid comparison.

To replay the [offline verifier](verify_abi_sds.py), place the seven files linked above under their displayed names in a private directory with the [S1 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC4380439.1/pone.0122515.s003.xlsx) saved as `s003.xlsx`. Use Python 3.11 or later with xlrd 2.0.2. The verifier requires exact SHA-256 matches for all eight files.

```sh
python3 -B verify_abi_sds.py --java "$JAVA" --jar "$JAR" --reference "$FILES" --out comparison.json
```

## Reproduce the ART Illumina human benchmark

**Use the same operating system and ART binary for exact FASTQ comparisons.** Even with identical human assembly excerpts, settings and seeds, the official Windows and Linux builds produced different quality scores. Within each platform the adapter matched all 60 directly generated FASTQs byte for byte. Keep the platform, executable digest, input digests, seed table and logs with the results.

The [P247 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597825/) report 15× per phased HPRC assembly. The [authors' instructions](https://zenodo.org/records/15879519/files/README.md?download=1) specify fifteen separate command invocations at nominal 1× on each haplotype. The adapter follows those instructions. Each invocation uses the HS25 profile, paired 150-base reads, a mean fragment length of 500 bases and a standard deviation of 20. The release automatically pairs reads when mean and standard deviation are supplied. No alignment files are requested.

### Review the seeds or run the original release

Download the authors' [sim_seeds.txt.gz](https://zenodo.org/records/15879519/files/sim_seeds.txt.gz?download=1). The Java planner checks the complete decompressed table by digest. Plain and gzip files are accepted. It retains all 1,320 entries in order, converts hexadecimal seeds to decimal integers for ART and reports a repeated value on HG02109. The two draws sharing that seed may be correlated. Omit `--sample` from `plan` to inspect all 44 samples.

```sh
java -jar "$JAR" art-illumina plan --seeds sim_seeds.txt.gz --sample HG00438 --out plan --no-log --no-config
```

**If installation is unavailable or prohibited, skip simulation.** The other three commands run in Java alone. For simulation, use Python 3.11 or later on Windows or Linux x86-64. Run [install_art_illumina.py](install_art_illumina.py) from this directory in a private working area. It downloads the [NIEHS MountRainier release](https://www.niehs.nih.gov/research/resources/software/biostatistics/art) or accepts the official archive with `--archive FILE`. The installer checks the archive, executable and GPLv3 text. ART Illumina 2.5.8 reports June 7, 2016 in these binaries. Keep the private runtime intact. See [Huang et al.](https://pubmed.ncbi.nlm.nih.gov/22199392/).

**Check disk space first.** A diploid run writes 60 uncompressed FASTQs and temporarily stages both assemblies. Whole human assemblies can require hundreds of gigabytes of free space. Keep all data private and use new output directories. For a small check, [art_illumina_examples.py](art_illumina_examples.py) verifies the [HPRC Year 1 assembly index](https://github.com/human-pangenomics/HPP_Year1_Assemblies/blob/12656b82a42cd4ec6d421abe7fd4ebdeca74b41c/assembly_index/Year1_assemblies_v2_genbank.index) and reads two short byte ranges. It writes the first 12,000 bases of the first contig of each HG00438 assembly. These excerpts are separate controls and may cover different loci.

```sh
python3 -I -B install_art_illumina.py --out art-runtime
python3 -I -B art_illumina_examples.py --out examples
java -jar "$JAR" art-illumina run --runtime art-runtime --seeds sim_seeds.txt.gz --sample HG00438 --hap1 examples/HG00438.1.fa --hap2 examples/HG00438.2.fa --out simulation --no-log --no-config
java -jar "$JAR" art-illumina check --first simulation/reads/h1_r01_1.fq --second simulation/reads/h1_r01_2.fq --out qc --no-log --no-config
```

For the original study design supply the matching phased human FASTAs for one published sample at a time. The paper points to the [HPRC assembly archive](https://zenodo.org/records/5826274). Check the sample and haplotype orientation. Plain or gzip FASTA is accepted. Each invocation runs serially with a `--timeout` default of 21,600 seconds. The nominal depth can differ from the realized depth due to masking and rounding.

**Keep mates and replicates together.** Read identifiers can recur across separate ART runs. The adapter preserves them without merging or deduplicating. `plan.tsv` records haplotype, replicate and both seed formats. `runs.tsv` adds the relative mate paths and the plain FASTQ checks. `check.tsv` gives paired records, bases, bases at Phred 30 or higher, and ambiguous bases. Counts include both mates. The checker validates lengths, synchronized IDs and mate order.

### Compare the published haplotype quality scores

The separate Java `qv` command reads an original Locityper evaluation table. It does not call a genotyper. Extract `locityper-benchmarking.tar.gz` from the [study archive](https://zenodo.org/records/15879519) and retain the original tab-separated contents. Use one file per run from the QV directory, choosing `loo_sim`, `loo_illumina`, `full_sim` or `full_illumina` with the `.csv.gz` suffix. Plain tables work too.

```sh
java -jar "$JAR" art-illumina qv --table locityper-benchmarking/QV/loo_sim.csv.gz --out quality --no-log --no-config
```

`summary.tsv` reports the [256 CMRG target loci and study statistics](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM4_ESM.xlsx). The [plotting code](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/plots/barplots-rev.r#L107-L125) selects scored haplotypes at these targets. The [quality rules](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/plots/common.r#L29-L46) group raw values before replacing infinite QV with a size-dependent bound for the mean and median. The output counts unavailable haplotypes and excludes them from the denominator. Fractions range from 0 to 1.

| Panel | Input | Samples | Scored haplotypes | Median QV | QV ≥ 33 |
|---|---|---:|---:|---:|---:|
| Leave-one-out | Observed | 40 | 20,350 | 35.27 | 58.81% |
| Leave-one-out | Simulated | 44 | 22,383 | 35.65 | 60.69% |
| Full | Observed | 40 | 20,350 | 47.11 | 93.96% |
| Full | Simulated | 44 | 22,383 | 47.62 | 98.03% |

These four summaries reproduce Supplementary Table 2 from archived scores. The small ART check produced 1,200 read pairs per platform. The original 44 whole-genome simulations and downstream genotyping were not rerun.

**Read WARNINGS.md, analysis-status.json, manifest.yaml and logs before using outputs.** SKIP3 means an input or runtime is unavailable. Supply the indicated prerequisite only when permitted. For FAIL2 inspect release integrity, the seed file, phase tags, available disk and logs before retrying in a new directory. For NO_RESULT check empty replicates, covered regions and missing scores. A partial evaluation table cannot establish the published cohort results.

The [ART verifier](verify_art_illumina.py) runs the example through the CLI and directly through ART. The [score verifier](verify_art_qv.py) independently checks the original four evaluation tables against the workbook. Supply `--supplement FILE` to use the original workbook offline. Set `JAVA` and `JAR` to the Java executable and toolbox paths.

```sh
python3 -I -B verify_art_illumina.py --java "$JAVA" --jar "$JAR" --runtime art-runtime --seeds sim_seeds.txt.gz --hap1 examples/HG00438.1.fa --hap2 examples/HG00438.2.fa --out art-check.json
python3 -I -B verify_art_qv.py --java "$JAVA" --jar "$JAR" --benchmark locityper-benchmarking.tar.gz --out qv-check.json
```

## Annotate human HLA and KIR assemblies with Immuannot

**Check the release before using a baseline.** The [P247 Methods](https://www.nature.com/articles/s41588-025-02362-4) describe assembly-based HLA and KIR ground truth using IPD-IMGT/HLA 3.55 and IPD-KIR 2.13. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM2_ESM.pdf#page=1) specifies [Immuannot e8da19c](https://github.com/YingZhou001/Immuannot/tree/e8da19c10e3563bf5d7ffd35fd85fd01dbebd6d4). Earlier HPRC calls differ. Use the [published baseline](https://zenodo.org/records/15879519) for a score replay.

### Install a private runtime and annotate an assembly

Use Linux x86-64, Python 3.11 or later, Bash, GNU command-line utilities including getopt, gzip and Java 21. Run the [installer](install_immuannot.py) from this directory. Use a new private runtime directory and leave its contents unchanged. The installer checks the source archive, [minimap2 2.17-r941](https://github.com/lh3/minimap2/releases/tag/v2.17) and [Data-2024Feb02](https://zenodo.org/records/10948964). This minimap2 version is for the upstream example. Its use in the paper's Immuannot step is unconfirmed. For offline installation provide all three archive paths with `--source`, `--minimap2` and `--reference`. **If installation is prohibited or fails, skip annotation.** You can still convert existing GTFs in Java.

```sh
BIN="$HOME/immuannot-e8da19c"
python3 -I -B install_immuannot.py --out "$BIN"
java -jar "$JAR" immuannot run --runtime "$BIN" --assembly "$BIN/example/test.fa.gz" --sample CONTROL --out example-out --no-log --no-config
```

**Reference adjustment required.** The original example failed with the unaltered reference table. On line 41,128, the supplemental HLA-DRB3 record HLA00895x is labeled 3.52.0 and contains spaces at two field boundaries. Both the direct control and the Java adapter change only those separators to tabs in a temporary copy. They verify the original and adjusted table digests. The adapter reports the adjustment in `WARNINGS.md` and records both digests in `manifest.yaml`. The downloaded archive, installed reference and upstream code stay unchanged.

For a diploid sample supply separate haplotype sequences with `--assembly H1.fa.gz --assembly2 H2.fa.gz`. Plain FASTA also works. Each run uses one CPU and processes haplotypes in order. The default `--timeout` is 21,600 seconds per haplotype. Keep identifiers, GTFs, logs and tables private. Use a new output directory each time.

### Convert existing annotations and compare calls in Java

Make a tab-separated manifest with header `sample`, `hap1`, `hap2` in that order. Give one row per sample and absolute GTF paths or paths relative to the manifest. Use a dot for an absent second GTF. The example below uses the previous single-assembly output. Supply the study-format predictions from [T1K conversion](#call-and-review-human-hla-and-kir-with-t1k) with matching sample and gene names.

```sh
printf 'sample\thap1\thap2\nCONTROL\texample-out/hap1.gtf.gz\t.\n' > cohort.tsv
java -jar "$JAR" immuannot convert --samples cohort.tsv --out converted-baseline --no-log --no-config
java -jar "$JAR" immuannot compare --baseline converted-baseline/baseline.tsv --predictions predictions.tsv --out per-copy --no-log --no-config
```

The [conversion](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/hla/convert_annot.py) keeps alternatives separated by a vertical bar and preserves copy order. The [scoring rules](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/hla/accuracy.py) assign copies by the best allele agreement, retaining the first tied assignment. The Java implementation supports up to 16 copies per gene. Inspect `scores.tsv` before using the pooled counts in `summary.tsv`.

**Interpret missing values carefully.** An unavailable input (`<INPUT_MISSING>`) is excluded from the pooled comparison. Zero copies (`<MISSING>`), an unassigned consensus (`<UNKNOWN>`) and an absent or empty second haplotype (`<HAPLOID>`) have different meanings. The authors' scoring can count two placeholders as a full match. A missing prediction opposite an unknown allele can therefore count as agreement. A partial assembly alone cannot establish a deletion.

**Read WARNINGS.md, analysis-status.json, manifest.yaml and any haplotype logs.** SKIP3 means a prerequisite is unavailable. Supply the indicated file or runtime before retrying. For FAIL2 check input format, runtime integrity and timeout, then retry in a new directory. For NO_RESULT check consensus transcripts, sample overlap and identifiers before interpreting any output.

### Reproduce the two checks

Keep [direct_immuannot.py](direct_immuannot.py) beside [verify_immuannot_run.py](verify_immuannot_run.py). Put the authors' [convert_annot.py](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/hla/convert_annot.py), [accuracy.py](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/hla/accuracy.py) and [common.py](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/common.py) together. Use a trusted private working directory. Set `JAR` and `JAVA` to absolute paths to the toolbox and Java executable.

```sh
python3 -I -B direct_immuannot.py --runtime "$BIN" --out direct
python3 -B verify_immuannot_run.py --runtime "$BIN" --jar "$JAR" --java "$JAVA" --converter convert_annot.py --control direct --out linux.json
```

The direct example has 21 gene and 21 transcript records. The comparison checks the decompressed GTF except its date line, the converted table, runtime inventory integrity, missing software, malformed input and timeout handling.

For the separate [native comparison](verify_immuannot.py), install NumPy in the test environment. Supply the older [HPRC archive](https://zenodo.org/records/8372992) and two unchanged compressed files from the [study benchmark](https://zenodo.org/records/15879519).

```sh
python3 -B verify_immuannot.py --java "$JAVA" --jar "$JAR" --converter convert_annot.py --accuracy accuracy.py --hprc hprc.tar --truth locityper-benchmarking/HLA/immuannot.csv.gz --evaluations locityper-benchmarking/HLA/t1k.csv.gz --out replay.json
```

Java and Python agreed on 3,072 rows from 95 primary GTFs across 48 samples. One backup was excluded. The older HLA 3.52 and KIR 2.12 release differs from the P247 baseline on 499 of 2,976 shared sample–gene pairs. The original P247 GTFs were unavailable. The separate round trip reconstructs fields from 3,038 published rows across 49 samples. Replaying predictions recovered from the archived scores reproduces all 14,177 per-copy rows. This tests the formats and scoring. Independent cohort annotation and genotyping remain unverified.

Credit [IPD-IMGT/HLA](https://www.ebi.ac.uk/ipd/imgt/hla/licence/) to Barker DJ, Natarajan RHL, Cooper MA, Hopper SJF, Yates AD, Marsh SGE and Robinson J, Nucleic Acids Research 54, D1152–D1158. Credit [IPD-KIR](https://www.ebi.ac.uk/ipd/kir/licence/) to Robinson J, Halliwell JA, McWilliam H, Lopez R and Marsh SGE, Nucleic Acids Research 41, D1234–D1240. Consult the database terms before redistribution.

## Call and review human HLA and KIR with T1K

**Check the DNA index before starting.** The [P247 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597825/) identify T1K 1.0.5, the HLA WGS preset with 15 allele units and a colon delimiter, and the KIR WGS preset. The allele releases reported for the Immuannot truth set do not establish which indexes T1K used. Record your own reference release, digest and panel. Never infer a diploid genotype by duplicating a single reported slot.

### Install and run the paired FASTQ adapter

Use Linux x86-64, /usr/bin/perl, libgcc, libstdc++ and zlib. The [installer](install_t1k.py) verifies the [Bioconda 1.0.5 build](https://anaconda.org/bioconda/t1k/files) and four executable digests. It writes a new private directory. The original code is [MIT licensed](https://github.com/mourisl/T1K/blob/c02398b17aba11fee9b1bc76fce8237907c167c7/LICENSE). Use a simple runtime path without spaces. Add `--archive t1k-1.0.5-h43eeafb_0.tar.bz2` to install from a local copy. If installation is prohibited or unavailable, **skip genotyping**. The two Java operations below work with existing data.

```sh
python3 -I -B install_t1k.py --out "$HOME/t1k-1.0.5"
java -jar "$JAR" t1k run --runtime "$HOME/t1k-1.0.5" --panel hla --reference hla_dna_seq.fa --read1 R1.fq.gz --read2 R2.fq.gz --sample TEST --out hla-out --no-log --no-config
java -jar "$JAR" t1k run --runtime "$HOME/t1k-1.0.5" --panel kir --reference kir_dna_seq.fa --read1 R1.fq.gz --read2 R2.fq.gz --sample TEST --out kir-out --no-log --no-config
```

Supply a trusted [T1K DNA index](https://github.com/mourisl/T1K/tree/c02398b17aba11fee9b1bc76fce8237907c167c7) with one uppercase ACGTN line per allele and ordered zero-based inclusive exon intervals. Check coordinates and identifiers. An invalid exon stops the run. For example, the HLA-C*04:09N entry in the older 3.44.0 control archive ends at coordinate 2816 on a 2770-base sequence. Use a verified compatible index. Do not silently edit or drop the allele.

Provide two synchronized four-line FASTQ files, plain or gzip, with matching read names, uppercase ACGTN, 1–1,024 bases and printable Phred+33 qualities. The adapter checks mate markers when present, limits lines to 16,384 bytes, and checks gzip integrity. Allow disk space for extraction and alignment. The wrapper uses one thread and a six-hour runtime timeout. Set `--timeout` in seconds from 1 to 604800 for other limits. Installations and runs use separate directories. The results keep the original genotype and representative allele tables, a log, converted tables, warnings and checksums. Generated read copies and the post-analysis VCF are temporary. Keep inputs, sample identifiers and result directories private.

### Convert an existing call or summarize published comparisons in Java

```sh
java -jar "$JAR" t1k convert --genotype t1k_genotype.tsv --allele t1k_allele.tsv --sample TEST --out converted --no-log --no-config
java -jar "$JAR" t1k evaluate --table t1k.csv.gz --out benchmark --no-log --no-config
```

* **Convert** takes plain tables from one sample and run. The genotype table is headerless with nine fields including a possibly empty final field. Existing eight-field files are accepted by convert. The rectangular `calls.tsv` retains the raw candidates, quality and secondary data. The [study converter](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/hla/convert_t1k.py) uses a three-field header and two separate scored allele columns in each data row. `predictions.tsv` follows this convention and omits the command comment. It uses the first secondary group, attaches candidates by common prefix with ties going to the first slot, then refines the first matching prefix in representative-file order. A zero-quality candidate remains visible as low confidence.
* **Evaluate** reads the tab-delimited `locityper-benchmarking/HLA/t1k.csv.gz` in [Prodanov’s Zenodo v4 benchmark](https://zenodo.org/records/15879519), or the same format as plain text without a gzip suffix. Use this with existing per-copy comparisons. It cannot derive accuracy directly from predictions alone. Inspect pooled counts in `summary.tsv`. The [plotting logic](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/plots/hla.r) counts full matches for two absent copies, four matched fields or all available positive baseline fields matched.
* **Study check** excludes rows with `<INPUT_MISSING>` on either side and retains `<MISSING>` copies. This reconstructs a 40-sample, 57-gene intersection. The sample identifiers match the separate Illumina QV table. The original sample and gene selection files were unavailable. Of 14,177 rows, 4,573 entered the comparison. Full matches total 2,053 of 3,204 MHC copies (64.1%) and 792 of 1,369 KIR copies (57.9%). These are reaggregated scores from the archive. The original cohort reads have not been recalled.

**Review `WARNINGS.md`, `analysis-status.json`, `manifest.yaml` and, after execution, `t1k.log`.** For SKIP3 supply the missing prerequisite or leave the run skipped. For FAIL2 check the tool version, permissions, reference coordinates, mates and output path. Retry in a new directory. Check the console if preflight failed. NO_RESULT means no usable calls or comparisons. Review coverage, missing slots and quality before interpreting any retained rows.

### Reproduce T1K checks

Use Python 3.11+, a private TMPDIR, the installed runtime and the [independent verifier](verify_t1k.py). Supply the [T1K authors’ archives](https://github.com/mourisl/T1K_manuscript_evaluation/tree/8a57d90a948aa9a4c80919153e3710cd37df334f) extracted in a private workspace. Use `hlaidx_3_44_0.tar.gz` and `kiridx_2_10_0.tar.gz`. Keep [convert_t1k.py](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/hla/convert_t1k.py) and [common.py](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/common.py) together in a trusted directory. The verifier checks file digests, constructs two-gene controls with 12 alleles per panel, compares both original output tables and checks the Java conversion and archived summary. The HLA control uses only HLA-A and HLA-B.

```sh
python3 -I -B verify_t1k.py --runtime "$HOME/t1k-1.0.5" --jar "$JAR" --converter convert_t1k.py --hla hlaidx/hla_dna_seq.fa --kir kiridx/kir_dna_seq.fa --evaluations locityper-benchmarking/HLA/t1k.csv.gz --out comparison.json
```

Credit [IPD-IMGT/HLA](https://www.ebi.ac.uk/ipd/imgt/hla/licence/) to Barker DJ, Natarajan RHL, Cooper MA, Hopper SJF, Yates AD, Marsh SGE and Robinson J, Nucleic Acids Research 54, D1152–D1158. Credit [IPD-KIR](https://www.ebi.ac.uk/ipd/kir/licence/) to Robinson J, Halliwell JA, McWilliam H, Lopez R and Marsh SGE, Nucleic Acids Research 41, D1234–D1240. Consult the database terms before redistribution.

## Count human reference k-mers with Jellyfish

**Match the assembly and check the filter before interpreting zeros.** The [P247 Methods](https://www.nature.com/articles/s41588-025-02362-4) describe comparing canonical 25-mer counts across the genome and the locus. They identify Jellyfish 2.2.10 and Locityper 0.18.0. The paper leaves some counting options unspecified. The example follows the [Locityper reference guide](https://locityper.vercel.app/target), which drops singletons and uses two-byte counters. These operations run in Java without installing either upstream program.

```sh
java -jar "$JAR" jellyfish count --reference genome.fa --k 25 --lower-count 2 --out-counter-len 2 --memory-mib 128 --out counts --no-log --no-config
java -jar "$JAR" jellyfish verify --database counts/counts.jf --out checked --no-log --no-config
java -jar "$JAR" jellyfish query --database counts/counts.jf --input alleles.fa --out queried --no-log --no-config
java -jar "$JAR" jellyfish locus --database counts/counts.jf --locus target.fa --haplotypes alleles.fa --out projected --no-log --no-config
```

Use a new output folder for each run. Supply plain or gzip FASTA, ASCII bases, unique first-token identifiers and LF line endings. Counting combines reverse complements, breaks at ambiguous bases and never crosses sequence records. A carriage return in a sequence line interrupts count and query windows as in the tested Linux executable. Normalize wrapped CRLF input to LF on a separate copy if continuity is intended. Use one assembly as the reference. Keep private inputs and results off public repositories.

* **Count** accepts k from 1 through 31, a positive lower threshold and one to four counter bytes. Defaults are 25, 1 and 4. The sort buffer accepts 1 to 1,024 MiB. Allow extra heap and disk for sorted temporary runs and merging. Inspect `stats.tsv` for total occurrences, distinct words, singletons, peak count, stored words and clipping. Increase counter width to preserve large counts. Use a threshold of 1 if singletons matter.
* **Verify and query** accept canonical [Jellyfish binary/sorted databases](https://github.com/gmarcais/Jellyfish/blob/v2.2.10/include/jellyfish/binary_dumper.hpp) in the supported size range. Verify scans records and checks ordering. Also compare the file SHA-256 with the original producer manifest. A file shortened by a whole record can still pass structural checks. In `query.tsv`, `start0` is zero-based and `raw_count` is the stored count. Zero includes both absent and filtered words. Keep the filter metadata with the database.
* **Locus** requires odd k and one matching reference interval in `target.fa`. Omit `--haplotypes` for a reference-only table. Give unambiguous haplotypes in the original panel order to produce `kmers.bin.lz4` alongside `locus.tsv`. Add `--compare original/kmers.bin.lz4` to require equality after decompression. This panel component alone cannot genotype a sample.
* **Interpretation** follows the [0.18.0 count code](https://github.com/tprodanov/locityper/blob/a052a50c63d504f8e92dfc0cc5214b51d71a4b87/src/seq/counts.rs#L169-L224) and [reference masking](https://github.com/tprodanov/locityper/blob/a052a50c63d504f8e92dfc0cc5214b51d71a4b87/src/command/add.rs#L603-L628). Unmasked counts have a floor of one. The cap is 255 for one-byte databases and 65,535 otherwise. The cap is preserved as a sentinel. Off-target counts subtract local occurrences with a floor of zero. Affected reference windows are masked after ambiguity substitution. Check reference mismatch warnings before using the result.

**Read `WARNINGS.md`, `analysis-status.json` and `manifest.yaml` before using outputs.** SKIP3 indicates a missing or unreadable input. Supply the indicated file. If preflight cannot read a query file or create the destination, check the console for FAIL2 and correct permissions. In this case there may be no report folder. FAIL2 requires correcting the data, options, storage or destination and retrying in a fresh directory. NO_RESULT means no qualifying words or windows. Check masking, length and thresholds before proceeding. An empty count produces no database.

### Reproduce the comparison

The [independent verifier](verify_jellyfish.py) requires Linux with Python 3.11+, Java, GNU sort, samtools and the original [Jellyfish 2.2.10](https://github.com/gmarcais/Jellyfish/releases/tag/v2.2.10) and [Locityper 0.18.0](https://github.com/tprodanov/locityper/tree/a052a50c63d504f8e92dfc0cc5214b51d71a4b87) executables on PATH. Skip this comparison if installation is unavailable. Set a private writable TMPDIR and run from this directory without Python optimization.

```sh
python3 -I -B verify_jellyfish.py --jar "$JAR" --out synthetic.json
python3 -I -B verify_jellyfish.py --jar "$JAR" --reference hg38.chr21.fa --out chr21.json
```

The first run exercises filtered, unfiltered and saturated counts and failure handling. The second requires the pinned [Illumina hap.py chromosome 21 FASTA](https://github.com/Illumina/hap.py/tree/84011695b2ff2406c16a335106db6831fb67fdfe/example/happy). The verifier checks the input digest, every stored key and count, raw queries and both decoded Locityper panel comparisons. The public control uses chromosome 21 alone and two constructed haplotypes. Genome-wide counts and the authors’ cohort remain untested.

## Prepare human VCFs with vt

The [P247 supplement, section 2.1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM1_ESM.pdf#page=6) names vt 0.57721 for variant preparation. The [authors’ commands](https://github.com/tprodanov/locityper-bench/tree/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2#comparing-vcf-files) specify duplicate removal separately. The same release was tested here for all three vt operations.

**Keep 1KGP undecomposed.** The released workflow explicitly exempts those calls, despite broader wording in the supplement. The command returns SKIP3 for `--call-set 1kgp`. Use the original 1KGP calls for that branch. For HPRC, PanGenie and Locityper, select `hprc`, `pangenie` or `locityper`. Use `other` for a separate control. These names select the preparation policy. They do not select a sample or infer the origin of a file.

### Runtime and example

Where installation is permitted, use a private Linux environment with [vt 0.57721](https://github.com/atks/vt/releases/tag/0.57721), [BCFtools 1.21](https://github.com/samtools/bcftools/releases/tag/1.21) and tabix from [HTSlib 1.21](https://github.com/samtools/htslib/releases/tag/1.21). Set `JAR`, `VT`, `BCF` and `TABIX` to the toolbox and the three executable paths.

The default SHA-256 identifies the executable in the [Ubuntu Noble amd64 package](https://archive.ubuntu.com/ubuntu/pool/universe/v/vt/vt_0.57721+ds-3build2_amd64.deb), version 0.57721+ds-3build2. The package has SHA-256 `b470dfbbd5b9b5bd0466138492bacc02978c4cbc0d9f1806ce0ad9c37b074dd0`. Its vt executable has SHA-256 `efa6e81ef96352a1bca1e491d98bbbd8ad02c3d35ca523fa5acdb8c6c92585a5`. The [tagged version header](https://github.com/atks/vt/blob/0.57721/version.h) explains the older runtime banner `0.5772-60f436c3`. For a different approved build of that release, pass `--vt-sha256 HEX` with a digest from an independently verified source or build record. Verify that build on the controls below.

```sh
java -jar "$JAR" vt-prepare --vt "$VT" --bcftools "$BCF" --tabix "$TABIX" \
  --reference genome.fa --input calls.vcf.gz --call-set pangenie \
  --out prepared --no-log --no-config
```

Use a plain reference FASTA and a plain or gzip-compressed VCF with matching assembly, contigs and reference alleles. Supply a new private output directory with enough space for a reference copy, the calls and uncompressed intermediates. The staged reference can acquire a new FASTA index without changing the original. The default timeout is 3,600 seconds per invocation. Set `--timeout` from 1 to 86,400 seconds if needed.

The adapter runs `bcftools norm -m-any -f`, `vt decompose_blocksub -a`, `vt normalize -r`, `bcftools sort`, `vt uniq` and `tabix -p vcf`. It checks each exit code, validates record totals and checks the index against the prepared calls. Automatic mode retries the decomposition without `-a` when the aligned process exits unsuccessfully. A timeout, invalid counts or any other failed stage stops the run. Set `--mode aligned` or `--mode simple` to force one path.

### Warnings and required actions

**Read WARNINGS.md, analysis-status.json, vt.log and manifest.yaml before using the results.** Keep identifiers, calls and diagnostics private.

- **DUPLICATES REMOVED** reports how many records were dropped. The [original uniq implementation](https://github.com/atks/vt/blob/0.57721/uniq.cpp) can discard different genotypes, IDs, quality, filters and annotations for the same allele. Inspect the original records. Do not assume a consensus genotype.
- **ALIGNED DECOMPOSITION FAILED** means simple mode was attempted. Check the recorded mode and review complex alleles before comparison.
- **SKIP3** means that an input or executable is unavailable or the 1KGP exception applies. If installation is prohibited, leave the analysis skipped. **FAIL2** requires correction of the reported option, release, input or runtime failure. Retry in a new directory. Neither outcome provides a prepared VCF.
- **NO_RESULT** means an indexed VCF with zero records. Check the input selection. An empty result establishes no concordance.
- For valid completed outputs, retain `prepared.vcf.gz` and `prepared.vcf.gz.tbi` together. Supply the single-sample files to [rtg-eval](#compare-single-sample-vcfs-with-rtg-tools) when appropriate. For phased small and structural calls see [RTG merging](#merge-human-vcfs-with-rtg-tools).

### Check the installation

With Python 3.11 or later and Java 17 or later, use the [independent verifier](verify_vt_prepare.py) in a private temporary directory where test programs can execute. Supply the same independently verified digest if using an alternative build.

```sh
python3 -I -B verify_vt_prepare.py --java "$(command -v java)" --jar "$JAR" \
  --vt "$VT" --bcftools "$BCF" --tabix "$TABIX" --out synthetic.json
```

The synthetic comparison includes split alleles, shifted deletions, exact duplicates, block substitutions, empty input and error handling. Two small test programs simulate a failed alignment and incomplete normalization without modifying the upstream tools. To repeat the public control, use a new report name and add `--reference hg38.chr21.fa --input NA12878-GATK3-chr21.vcf.gz` from the [pinned Illumina hap.py example](https://github.com/Illumina/hap.py/tree/84011695b2ff2406c16a335106db6831fb67fdfe/example/happy). Of 144,646 input records, BCFtools split 4,904 multiallelic sites and realigned 3,689 records. All 151,457 final records and the chromosome-wide tabix query matched the direct workflow. This public control exercises the HPRC preparation branch. It does not reproduce the study cohort.

## Merge human VCFs with RTG Tools

**Check the input order before using any merged genotype.** RTG Tools 3.12.1 can retain only the first sample call at a conflicting position, even if it is missing. Its [merge implementation](https://github.com/RealTimeGenomics/rtg-tools/blob/32d4c2d2d340cb0288f68ddd008d29564bcfef13/src/com/rtg/vcf/VcfRecordMerger.java#L225-L394) can also discard allele-dependent fields. For separate records use `--mode separate`. Review `collisions.tsv`, `summary.tsv`, `rtg.log` and `WARNINGS.md` before interpreting the output.

[P247 Methods, page 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/PMC12597825.1.pdf#page=12) reports merging Sniffles 2.4 structural variants and existing DeepVariant 1.1.0 small variants with RTG Tools 3.12.1. The comparison used WhatsHap 2.3 for phasing. The paper and the [released analysis scripts](https://zenodo.org/records/14861388) do not specify the file order or merge switches. The example below puts structural calls first. Change that choice only after checking the provenance of your two files. This step does not phase genotypes, discard symbolic alleles, resolve contradictory spans or construct a consensus. The study describes those later consensus decisions separately.

### Run the original merger

Supply two sorted single-sample VCFs, plain, gzip or BGZF, on the same reference assembly. For P247 both must name the same person. Confirm the contig conventions, alleles, phase orientation and phase sets outside the program. The adapter checks sample names and conflicting declared contig lengths. Matching names and lengths alone cannot establish sample or build identity.

**If installation is prohibited and you lack a verified RTG.jar, skip this analysis.** When allowed, use Python 3.11 or later and [install_rtg.py](install_rtg.py) with a new private directory. The installer downloads the [official no-JRE ZIP](https://github.com/RealTimeGenomics/rtg-tools/releases/tag/3.12.1) or accepts it via `--archive FILE`. It verifies the archive, JAR and license hashes. Keep LICENSE.txt with RTG.jar. Set `JAR` to your OmicsMatic package and use fresh output paths.

```sh
python3 -I -B install_rtg.py --version 3.12.1 --out rtg3121
java -jar "$JAR" rtg-merge --rtg-jar rtg3121/RTG.jar --first phased-sv.vcf.gz --second phased-small.vcf.gz --out combined --no-config --no-log
```

The adapter verifies the 3.12.1 JAR and uses RTG bgzip and index on temporary copies. It runs vcfmerge in the supplied order. Keep `merged.vcf.gz` with `merged.vcf.gz.tbi`. The manifest records the input hashes, exact RTG arguments, mode and counts. RTG usage reporting and talkback are off. Allow local disk space for staging, indexes and output. Use private directories for genotypes and logs.

| Mode | Upstream option | Behavior |
| --- | --- | --- |
| `default` | None | Combine eligible records at the same start, taking the first sample call when they compete. |
| `preserve` | `--preserve-formats` | Keep conflicting records separate when FORMAT fields cannot be merged or the sample occurs twice. |
| `same-alt` | `--no-merge-alts` | Prevent combination of differing ALTs. Identical ALTs can still collide. |
| `separate` | `--no-merge-records` | Interleave both files without collapsing records. |

Use `--samples distinct` only for an intentional two-person merge. The output then has two sample columns. For any mode a header conflict fails by default. Review field type, number, meaning and units before specifying a comma-separated list of compatible IDs with `--force-merge`. RTG takes the first declaration for a forced conflict. Do not automatically force unknown fields.

The native audit compares sequential counts to tabix queries on both inputs and the result. It checks that every start survives and that no new start appears. The TBI format bounds the supported coordinates. In `collisions.tsv`, each row is one repeated chromosome and one-based POS, including repeats within a file. Variants with overlapping spans can have different starts. The counts describe records, not the number of biological events. In `summary.tsv`, GT columns count sample slots, with partially missing calls included under missing. Symbolic and multiallelic columns count records. Repeated positions count extra records beyond the first at each start.

### Replay the public controls

[rtg_merge_examples.py](rtg_merge_examples.py) downloads only the first 524,288 compressed bytes of each [public HG002 GRCh38 HiFi call set](https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/PacBio_HiFi-Revio_20231031/pacbio-wgs-wdl_germline_20231031/). For offline extraction pass `--source DIR` with these exact prefixes saved as `sv.bgzf.part` and `small.bgzf.part`. It verifies their SHA-256 hashes, reads complete BGZF blocks and keeps the original headers and all records with chr1 POS 1–1,000,000, including non-PASS and missing genotypes. These are DeepVariant 1.5.0 and pbsv 2.9.0 calls phased with HiPhase 0.10.2. The [P247 data release](https://zenodo.org/records/15879519) did not supply the matched phased comparator VCFs in the benchmark archive. This is an independent software comparison.

```sh
python3 -I -B rtg_merge_examples.py --out hg002
java -jar "$JAR" rtg-merge --rtg-jar rtg3121/RTG.jar --first hg002/sv.vcf --second hg002/small.vcf --force-merge DP,AD,END --out hg002-merged --no-config --no-log
python3 -I -B verify_rtg_merge.py --java "$JAVA" --jar "$JAR" --rtg-jar rtg3121/RTG.jar --examples hg002 --out merge-check.json
```

**The override above applies to these two control headers.** Their DP, AD and END descriptions differ. The [verifier](verify_rtg_merge.py) checks the default rejection before accepting the comparison as verified. It compares the merged header definitions and every data row to direct RTG calls. Set `JAVA` to the Java executable. Supply `--fixtures DIR` with the six [pinned RTG VCF fixtures](https://github.com/RealTimeGenomics/rtg-tools/tree/32d4c2d2d340cb0288f68ddd008d29564bcfef13/test/com/rtg/vcf/resources) listed in the script for offline use. Otherwise it fetches those VCFs and verifies their hashes. The distinct-sample fixture checks gave 20, 23, 23 and 36 records in the four modes listed above.

The 44 structural and 5,912 small-variant records shared 30 starts. Default merging collapsed 21 records. At each of those positions the merged genotype retained the allele call of the first file. Reversing the order changed 14 resolved genotypes, including three that became missing. These results concern this interval and these caller outputs only.

| HG002 input order | Mode | Records | Phased GTs | Collapsed records |
| --- | --- | ---: | ---: | ---: |
| Structural first | default | 5,935 | 995 | 21 |
| Small first | default | 5,935 | 993 | 21 |
| Structural first | preserve | 5,956 | 998 | 0 |
| Structural first | same-alt | 5,938 | 995 | 18 |
| Structural first | separate | 5,956 | 998 | 0 |

**On SKIP3** supply the indicated input or permitted runtime, otherwise skip the comparison. **On FAIL2** check both headers, sample and contig identities, sorting, allele indexes, disk space and the RTG log before retrying in a new directory. Failed merges publish no variant results. **NO_RESULT** means the merged VCF contains only a header. A completed merge does not establish phasing quality or the paper’s reported accuracy.

## Compare single-sample VCFs with RTG Tools

[Locityper supplementary section 2.1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM1_ESM.pdf#page=6) identifies **RTG Tools 3.12.1 vcfeval** and the HPRC Minigraph-Cactus baseline. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/41588_2025_2362_MOESM2_ESM.pdf#page=1) confirms the release. The [authors’ workflow](https://github.com/tprodanov/locityper-bench/tree/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2#comparing-vcf-files) compares each locus with an evaluation BED. The [R047 UK Biobank supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) lists RTG Tools 3.8.4 without naming its subcommand. The two releases are tested separately. The R047 command remains unknown.

For the separate P247 HiFi comparator use [rtg-merge](#merge-human-vcfs-with-rtg-tools). Supply prepared calls and a baseline to rtg-eval for comparison.

**Prepare a matched pair.** Use the same individual, assembly, contig names and appropriate confident regions. Use [vt-prepare](#prepare-human-vcfs-with-vt) to split multiallelic sites, decompose and normalize variants, remove duplicates and index the result. Its code leaves 1KGP calls undecomposed despite broader wording in the supplement. Supply the prepared VCFs and document that choice. This command does not perform those upstream steps.

### Installation and inputs

The [private installer](install_rtg.py) also supports `--version 3.8.4` for evaluation. For manual installation, when permitted, download the no-JRE ZIP from [RTG Tools 3.12.1](https://github.com/RealTimeGenomics/rtg-tools/releases/tag/3.12.1) or [3.8.4](https://github.com/RealTimeGenomics/rtg-tools/releases/tag/3.8.4). Extract the release in a private directory. Set `RTG` to its `RTG.jar` and `JAR` to the toolbox JAR. The command checks the upstream JAR against the selected release hashes. Diagnostic talkback and usage reporting are disabled. If installation is prohibited, skip the analysis.

```sh
java -jar "$JAR" rtg-eval --rtg-jar "$RTG" --reference genome.fa \
  --baseline base.vcf.gz --calls calls.vcf.gz --regions locus.bed \
  --locus REGION1 --tool pangenie --sample SAMPLE1 --out comparison \
  --no-log --no-config
```

Replace the example labels with the actual identifiers. The labels annotate output only. They do not select a VCF sample or change the evaluated intervals. Use sorted single-sample VCF files. The adapter stages, block-compresses and indexes both VCFs. Supply a reference FASTA, or use `--template genome.fa.sdf` for an existing RTG SDF. Provide enough temporary space for expanded inputs and the reference. Choose a new output directory outside the template.

RTG uses its default filter behavior and genotype-aware matching. The optional `--regions` uses evaluation regions (`-e`), allowing equivalent representations across a boundary. It does not prefilter both VCFs to the BED. Without it, check that both files cover the same regions. The default is one thread. Use `--threads` to set 1–64. For a separate QUAL-scored comparison omit the three labels and set `--score QUAL`.

### Interpret results and warnings

**Read WARNINGS.md, analysis-status.json and rtg.log before using the results.** Keep logs, source identifiers and the original split VCFs in an approved location.

- In `summary.tsv`, `None` denotes the unthresholded row. A second row can report an optimized threshold. Precision uses matched call records. Sensitivity uses matched baseline records. A single baseline variant can match two calls. Do not substitute one count for the other.
- `eval/` preserves RTG's outputs including `summary.txt`, the score curves and the true-positive, false-positive and false-negative VCFs. The adapter preserves undefined metrics as `NaN`. Review zero denominators and missing scores.
- For GQ scoring the three labels together request `varcall.tsv`. The native Java step follows the [authors’ completed-curve calculation](https://github.com/tprodanov/locityper-bench/blob/ed5c5b4c6f7495287a9fff6b62eb7666409ef2e2/combine_vcfevals.py). For each threshold 0, 1 and 10 it takes the last qualifying row in each SNP, non-SNP and weighted curve. The script treats a score of `None` as infinity and pads unavailable fields with `NA`. Inspect missing scores and retain fractional counts. See [P247 aggregation](../pangenie.md#reproduce-the-p247-published-comparison-in-java) for combining prepared counts over loci. The fallback for absent RTG directories is outside this command.
- **SKIP3** means a missing prerequisite. Supply the approved runtime and readable inputs. **FAIL2** means invalid options, an unsupported release or a failed comparison. Correct the issue and retry in a fresh output directory. **NO_RESULT** means no baseline variants were available for comparison. Check contig names, overlap and filters. Do not interpret it as perfect concordance.

### Validate against the release

Use Python 3.11 or later and Java 17 or later. Repeat with each upstream JAR. The [verifier](verify_rtg_eval.py) compares count tables, split VCFs and ROC data with a direct invocation. It checks representation changes, missing scores, self-comparison, interval boundaries, output protection and unavailable or invalid runtimes.

```sh
python3 verify_rtg_eval.py --jar "$JAR" --rtg-jar "$RTG" --out rtg-check.json \
  --locus chr22 --tool synthetic --sample CONTROL
```

For a separate public control use the [pinned Illumina hap.py example](https://github.com/Illumina/hap.py/tree/84011695b2ff2406c16a335106db6831fb67fdfe/example/happy). Run from a private directory containing these four files and set `VERIFIER` to the verifier path.

```sh
python3 "$VERIFIER" --jar "$JAR" --rtg-jar "$RTG" --out chr21-check.json \
  --reference hg38.chr21.fa --baseline PG_NA12878_hg38-chr21.vcf.gz \
  --calls NA12878-GATK3-chr21.vcf.gz --regions PG_Conf_hg38-chr21.bed.gz \
  --locus chr21 --tool gatk3 --sample NA12878
```

For the public control, both GQ and QUAL scoring yielded 58,176 matched baseline records, 494 false positives and 1,260 false negatives. Matched query records depended on the release. RTG 3.12.1 returned 58,198 and RTG 3.8.4 returned 58,199. Record the release with the results.

These controls test software behavior. They do not recreate the HPRC or UK Biobank study comparisons.

## Reproduce the audit

[review.json](review.json) pins the four PMC files for R047, section and paragraph locators, hashes, paper metadata and extra version citations. Article paragraph numbers refer to one-based paragraph order within the JATS body or back matter. Word ordinals include all paragraphs in document order, including table cells and empty paragraphs. Reporting summary pages were checked visually. For the P247 additions, the same source folder must contain the files named by `additional_uses` at their pinned SHA-256 values. Existing observations and citation links remain in order. The script confirms the PDF hashes and the selected XML and Word paragraph hashes. Review interpretation and visual transcriptions against the cited pages.

```sh
python -B tools/literature/roll_catalog.py --edition 20261220 --sources /path/to/pinned-files
python -I -B docs/literature/omics-catalog/verify.py --java /path/to/java --jar omicsmatic.jar --out catalog.json
python -I -B docs/literature/catalog-20261220/verify_loci.py --java /path/to/java --jar omicsmatic.jar --out controls.json
```

The [catalog generator](../../../tools/literature/roll_catalog.py) can reproduce the four tables from the prior edition and review record without downloading any papers. Omitting `--sources` skips checks of the original files. The [offline search verifier](../omics-catalog/verify.py) checks both packaged editions. [Independent locus controls](verify_loci.py) use exhaustive selection and a graph search, including ties, boundary cases, transitive components, very small P values, failures and an isolated published example.

## Check the full white blood cell association table

[Supplementary Table 19](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM11_ESM.xlsx) links the African ancestry analysis of UK Biobank field 30000 to [GWAS Catalog GCST90474458](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90474001-GCST90475000/GCST90474458/). The [study metadata](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90474001-GCST90475000/GCST90474458/GCST90474458.tsv.gz-meta.yaml) lists 8,694 participants, REGENIE 3.2.5 and one-based GRCh38 positions. The sample size can vary across variants.

Use the [original compressed GWAS-SSF table](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90474001-GCST90475000/GCST90474458/GCST90474458.tsv.gz) with MD5 `5e0f4018df02f0e3907c7f36e3a7e78f`. The [verifier](verify_gwas.py) requires Python 3.11 or later, allows up to 8 GiB of Java heap and writes temporary tables. Allow 8 GiB of free temporary space. It projects chromosome, position, variant ID and P value in source order with the trait set to WBC.

```sh
python -I -B docs/literature/catalog-20261220/verify_gwas.py --java /path/to/java --jar omicsmatic.jar --source GCST90474458.tsv.gz --out wbc.json
```

All 34,591,832 row decisions and all eight loci agreed with the independent Python calculation. Of 1,585 significant rows, 1,557 were suppressed by selected leads within 500 kb. The 28 selected leads contributed eight representatives and 20 merged leads. Within chromosomes, 177 significant rows shared a P value with another significant row across 70 tied groups. No P value was zero. Check the tie convention above before comparing reported lead IDs.

This check starts from public association statistics and tests the single-cohort grouping rule. It does not rerun REGENIE, test individual-level data or reproduce the study’s multi-ancestry analysis.
