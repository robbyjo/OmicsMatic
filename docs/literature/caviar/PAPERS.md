# CAVIAR in the 250-paper catalog

P104 used standalone single-trait CAVIAR to fine-map cell-specific cis-eQTLs in human dorsolateral prefrontal cortex. The fixed 250-paper corpus contains one direct use. P181 calculated an eCAVIAR-style score with SuSiE PIPs, and P183 used eCAVIAR for colocalization between RNA traits. [P104](https://doi.org/10.1038/s41588-026-02733-5) · [Corpus audit](SOURCE-ROLES.json)

## The study and its released command

The atlas comprises 1,384 genotyped donors, 5.6 million nuclei, eight cell classes and 27 subclasses. The study tested cis associations within 1 Mb of each transcription start site. For each eGene, the fine-mapping wrapper extracts matching records for the supplied interval, drops zero Z scores, aligns signed Z scores to study-genotype LD, and tests a locus only when at least one absolute Z is ≥ 2. PLINK computes signed correlations with a 5 Mb window and a 99,999-variant limit. The Perl converter orders variants by position. The wrapper calls `CAVIAR -l LD -z Z -c 1 -o PREFIX` and joins the posterior rows to the returned set IDs. The model permits at most one causal variant and includes the null configuration. [Methods](https://doi.org/10.1038/s41588-026-02733-5) · [Released analysis code](https://doi.org/10.5281/zenodo.21226934)

**Two details matter for a replay.** The Methods specify version 2.0.0. The script points to a 6 April 2017 cluster installation and supplies no executable checksum. The active Perl converter emits both a header and row IDs, then the script passes this labelled LD matrix directly to the cluster executable. The upstream readers tested here fail to reconstruct the intended coefficients from that format. For an independent run, verify both variant axes and dosage alleles before passing numeric LD to the original executable. [Dated source](https://github.com/DiseaseNeuroGenomics/nps_ad/tree/71323f6bb1354888f4998bbd72b515d8253bd5f8/analysis/freeze2/eQTL/finemap) · [Original reader comparison](ORIGINAL-READER.json)

P104 used the resulting variants in functional annotations for stratified LD score regression. It assigned zero outside credible sets and took the maximum PIP across genes for a variant in several sets. The paper describes accumulating PIPs to 0.95. CAVIAR 2.0 returns each variant’s marginal causal probability and its normalized share of total inclusion mass. It selects the set by accumulating the normalized shares. With at most one causal variant, their denominator is the posterior probability of a nonempty locus. [Original CAVIAR paper](https://doi.org/10.1534/genetics.114.167908) · [Release implementation](https://github.com/fhormoz/caviar/tree/3c97144cca75291557b9baa41639a8204dbd79f9)

## Published credible-set summaries

| Resolution | Cell types reported | Gene–cell entries | Range of median set sizes | Cell types at the endpoints |
| --- | ---: | ---: | --- | --- |
| Class | 8 of 8 | 44,185 | 10–22 variants | Oligodendrocytes, mural cells |
| Subclass | 24 of 27 | 80,291 | 10–30 variants | Oligodendrocytes, vascular leptomeningeal cells |

The supplementary links are transposed. The credible-set workbook is `41588_2026_2733_MOESM7_ESM.xlsx`, linked under Supplementary Table 4. The file linked under Table 1 (`MOESM4`) contains sample sizes by cohort and cell type. The links for Tables 2 and 3 also point to each other’s described contents. We verified every credible-set row and matched both median ranges in the paper. Adaptive, EN_L5_6_NP and EN_L5_ET have no fine-mapping row. Gene–cell entries can count a gene more than once across cell types. The excitatory-neuron class row counts 10,871 genes with credible sets. The paper reports 10,913 detected eGenes in that class. [Credible-set workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649572.1/41588_2026_2733_MOESM7_ESM.xlsx) · [All 32 rows](STUDY-TABLES.json)

**Data access.** The published code archive and public Synapse results-folder inventory contain no original per-locus LD, CAVIAR posterior files or credible-set members. Synapse lists eQTL summary tables, but its file endpoint requires sign-in. Participant-level study data require approval. Recovering a particular reported set requires the appropriate cohort inputs or per-locus outputs. [Study results](https://www.synapse.org/Synapse:syn61929918/wiki/629719) · [Source archive](https://doi.org/10.5281/zenodo.21226934)

## Independent brain eQTL checks

We selected four gene–variant examples named in P104 before querying GTEx. They include the astrocyte EGFR association, the dynamic neuronal NGEF example, and cis signals involving RERE and SUPT3H in the paper’s trans-regulation analyses. For each published rsID we evaluated a ±2 kb window in the GTEx v8 frontal-cortex BA9 dataset. Candidate variants were biallelic SNVs with complete genotypes and MAF ≥ 0.05 in the 503 European 1000 Genomes Phase 3 reference donors. We matched chromosome, position, REF and ALT, computed ALT-dosage correlations, and converted each two-sided GTEx P value and the sign of its t statistic to a standard-normal Z. An independent query verified each lead’s t statistic and genotype observation count. [GTEx API](https://gtexportal.org/api/v2/redoc) · [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase-3)

| Gene and P104 variant | GTEx lead observations | Matched variants | Maximum absolute Z | Original 2.0 set size | Whole-window marginal PIP sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| EGFR, rs74504435 | 175 | 15 | 4.21 | 2 | 0.827 |
| NGEF, rs1878289 | 175 | 24 | 2.61 | 21 | 0.195 |
| RERE, rs2120461 | 175 | 5 | 4.44 | 3 | 0.933 |
| SUPT3H, rs2677109 | 174 | 3 | 0.931 | Skipped | — |

Both packaged methods matched the original set IDs and 176 posterior values to the precision of the historical output. The original determinant rule added 0.1 to every LD diagonal for each of the three tested windows. The native run reported that adjustment as a warning. The selected sets contain 95.7%, 95.1% and 99.7% of the normalized weights. SUPT3H stays below the study’s screening threshold. These comparisons use bulk GTEx expression and reference-panel LD. The published PsychAD cell-type associations used their own genotypes, loci and statistical estimates. [Numerical comparison](STUDY-NATIVE.json)

## Reproduce and restore

Restore the original workbooks, source archive and population panel using the generation-qualified commands in the reference receipt. Use Python 3.11 or newer with requests and a tabix build supporting HTTPS. Set `STUDY_TOOLS` to the repository’s `tools/literature/caviar` directory. In a fresh directory run the commands below with the documented original 2.0 binary and packaged JAR. [Public reference checksums and restore commands](STUDY-REFERENCES.json) · [Original runtime](ORIGINAL.md)

```sh
python3 -B "$STUDY_TOOLS/study_synapse.py" --out synapse-tree.json
python3 -B "$STUDY_TOOLS/study_paper.py" --work . --out STUDY-TABLES.json
python3 -B "$STUDY_TOOLS/study_brain.py" --out brain --panel 1000G.panel
python3 -B "$STUDY_TOOLS/study_compare.py" --brain brain --jar "$OMICS_JAR" --executable "$CAVIAR_20" --out STUDY-NATIVE.json
```

The verified private archive preserves the regional source inputs, prepared locus data and scientific outputs. Its manifest gives relative recovery paths and per-file checksums. [Retention receipt](STUDY-PRIVATE-RETENTION.json)
