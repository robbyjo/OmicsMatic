# P201 · Differential isoform usage across three Indonesian populations

P201 applied DEXSeq to Salmon transcript counts in 115 whole-blood samples. The three comparisons involved Korowai (KOR, 19 men), Mentawai (MTW, 48) and Sumba (SMB, 48). The first population in each comparison is the reference. A positive difference in isoform fraction means greater relative usage in the second population. P201 is the sole direct DEXSeq application in the catalog’s 250 primary articles and 2,990 tool-use entries. [Paper](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Catalog source check](SOURCE-ROLES.json)

## Published results recovered

All 509 rows in Table S9 mapped through their *versioned* transcript IDs to Ensembl GRCh38 release 110. The three contrasts together contained **389 distinct switched transcripts in 239 genes**, reproducing the paper’s totals. The same mapping recovered every contrast’s gene count and the reported counts of genes with a predicted functional consequence. [Publisher’s Data S1, Tables S9 and S10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/mmc2.zip) · [Reconciliation](STUDY-TABLES.json)

| Comparison | Deposited isoform rows | Stable genes | Genes flagged for a consequence | Up / down in second population | Strict screen on printed dIF and q |
|---|---:|---:|---:|---:|---:|
| KOR → MTW | 165 | 110 | 77 | 83 / 82 | 165 |
| KOR → SMB | 244 | 158 | 106 | 124 / 120 | 243 |
| MTW → SMB | 100 | 66 | 36 | 51 / 49 | 98 |

The authors’ consequence flags gave 33 genes shared between the two KOR contrasts, three between KOR→MTW and MTW→SMB, and six between KOR→SMB and MTW→SMB. None occurred in all three. Throughout Table S9, 13 rows have the literal gene name `NA`. Those rows map to seven distinct Ensembl genes. Gene-name grouping alone undercounts genes in each comparison and creates a spurious three-way intersection. In Table S10, all 9,639 exon rows matched the Ensembl release in chromosome, endpoints, strand, width and gene name. The table provides complete exon sets for 1,321 transcripts, including all 389 in S9. It includes an additional Ensembl gene with the same MKKS symbol as a selected gene. [Ensembl release 110 annotation](https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz) · [Table verifier](../../../tools/literature/dexseq/study_tables.py)

**Three selected isoforms sit on the displayed cutoff.** All 509 deposited isoform q values are below 0.05. A strict `abs(dIF) > 0.1` screen on the published dIF returns 506 rows. TAMALIN in KOR→SMB and HIPK2 in MTW→SMB each have displayed dIF −0.100, and SLC6A4 in MTW→SMB has +0.100. The authors’ pre-rounding values are unavailable. Subtracting the two printed condition means gives a dIF differing by 0.001 for 112 rows. Use the deposited dIF for a published-value comparison, retain its rounding warning, and use unrounded values for a fresh selection. Each sheet’s supplied ranks are consecutive and its q values are in ascending order. [Statistical checks](STUDY-TABLES.json) · [Packaged selection verification](STUDY-NATIVE.json)

The q values also reproduce two examples highlighted in the article. The IL18RAP isoform ENST00000264260.6 increases in KOR→MTW (dIF +0.280, q = 5.63 × 10⁻²⁷) and decreases in MTW→SMB (−0.150, q = 1.84 × 10⁻⁸). The BST1 isoform ENST00000265016.9 increases in KOR→SMB (+0.104, q = 1.32 × 10⁻⁴). These are the observed cohort contrasts in Table S9. [Original results and figure](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568790/)

## What the study fit requires

The authors’ `IST_DEX` helper imports Salmon counts and abundances with IsoformSwitchAnalyzeR. Its `preFilter` call uses a gene expression cutoff of 1, an isoform expression cutoff of 0, and removes single-isoform genes. The paper reports adjustment for RIN, sequencing batch, age and blood-cell proportions. The script supplies the external design as `myDesign`. For corrected fractions, the helper applies robust limma batch correction to log₂(abundance + 1), converts back to abundance, sets negative values to zero, computes within-sample isoform fractions, and rounds those fractions to three decimals before taking condition means. The dIF is the second mean minus the first. [Pinned author code](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/ISA/IsoformSwitchingAnalysis.R)

For each pair, the helper rounds transcript counts, constructs a DEXSeq dataset, estimates size factors and dispersions, and runs the differential usage test. Both models include sample, exon and the covariate-by-exon terms. The full model adds condition-by-exon. The helper calls `DEXSeqResults(independentFiltering=FALSE)`, uses its adjusted P value at the transcript level, and takes the minimum available isoform adjusted P value for the gene comparison. Its default gene retention calls `extractSwitchPairs` with `onlySigIsoforms=FALSE`, a dIF cutoff of 0.1 and alpha of 0.05. The resulting Table S9 contains selected rows. A minimum computed from this table summarizes only the supplied isoforms. [Author’s IST_DEX helper](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/ISA/IsoformSwitchingAnalysis.R)

**Original cohort model fitting requires additional inputs.** The deposited code refers to local Salmon quantifications and `myDesign`. Neither Data S1 nor the linked source repository provides those sample-aligned matrices, raw isoform P values or the complete preselection testing family. The linked Figshare project provides nominal and permutation sQTL results from a different analysis. The original DEXSeq installation version is unspecified. The public reconstruction begins at the released aggregate estimates. Re-estimating cohort dispersions, raw tests or global BH adjustments requires authorized counts and covariates. Original-runtime qualification on separate public data has its own evidence. [Study data access](https://ega-archive.org/studies/EGAS00001003671) · [Figshare project](https://melbourne.figshare.com/projects/Profiling_genetically_driven_alternative_splicing_across_the_Indonesian_Archipelago/204111) · [Original analysis code](https://gitlab.svi.edu.au/igr-lab/indo_splicing)

## Restore and rerun

Restore Data S1, the named Ensembl GTF and its upstream checksum list using the generation-qualified commands in the reference receipt. The verified private study inventory records the complete author helper, checked inputs and scientific outputs for this comparison. [Public reference objects](STUDY-REFERENCES.json) · [Private readback summary](STUDY-PRIVATE-RETENTION.json)

```sh
python3 tools/literature/dexseq/study_tables.py \
  --data-s1 mmc2.zip --gtf Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz --out study
java -jar omicsmatic.jar dexseq switches \
  --results study/published-switches.tsv --out stable-gene-results
```

The table verifier preserves the source columns and appends the stable Ensembl gene ID. The packaged verifier repeats the screen using both the workbook’s original gene-name column and the additional verified stable ID. [Packaged verifier](../../../tools/literature/dexseq/study_native.py)
