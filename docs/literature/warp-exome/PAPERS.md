# WARP in the two exome studies

Two of the 250 archived papers explicitly used the Broad Exome Germline Single Sample workflow. Both report processing individual exomes before cohort or family analysis. The study comparisons below use released results and the corresponding workflow versions. [250-paper source audit](PAPERS-SOURCE-ROLES.json) · [Study comparison](STUDY-COMPARISON.json)

## P168 · Genes & Health plasma proteomics

The Broad Institute used Twist capture, paired-end 150-base NovaSeq 6000 reads, and BWA-MEM with the hg38 ALT reference. Workflow v3.0.0 produced per-person CRAMs and HaplotypeCaller gVCFs using Picard 2.23.8, GATK 4.2.2.0 and SAMtools 1.11. The investigators excluded chrY and MT from calling and used diploid chrX for both sexes. Delivered CRAMs had over 85% of Twist target bases at greater than 20× coverage. Subsequent cohort QC included GENCODE exon coverage and exclusion for FREEMIX above 0.03. Hail and GATK joint genotyping, protein association testing and fine-mapping followed the single-sample workflow. [Article and methods](https://doi.org/10.1038/s41588-026-02697-6) · [Published analysis code](https://github.com/comp-med/seer-pqtl-elgh/tree/81413cefd32520d036c53f88e8c2922db55546c0)

In Supplementary Table 9, each of the 483 exonic associations used 1,418 participants. The table contains 418 distinct exonic variant IDs. Their chromosome, position and both alleles agree with the IDs, and every first allele agrees with the GRCh38 reference at its published coordinate. Nine exonic rows encode chromosome X as 23 in the chromosome column. Broad's public calling intervals fully contain all 418 variant spans, and the public evaluation intervals contain 281. The authors' actual target BED and run manifest are unavailable.

The other 734 associations used imputed genotypes in 1,413 participants. For 86 of these rows only the second allele matches GRCh38. Across both sources, Table 9 recovers the article's 1,217 significant associations, 1,016 distinct lead IDs, 978 protein groups, and 94 absolute effect estimates above one standard deviation. For all 1,217 rows, the reported negative log10 P is within 0.002 of the value recalculated from the displayed one-degree-of-freedom chi-square statistic. **One published count differs.** The paper reports 1,026 associations with at least three supporting peptides. The released column gives 1,097 of 1,217 (90.1%). [Supplementary tables, ST9](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx) · [Complete numerical checks](STUDY-COMPARISON.json)

**Original cohort calling skipped.** Individual genomic and linked data require Genes & Health approval. The released fine-mapping code refers to the study exome PLINK files using placeholders. Re-running historical calls or checking per-person target depth and contamination requires authorized reads, the actual assay intervals, and the run configuration. [Access application](https://www.genesandhealth.org/researchers/apply-for-access/) · [Authors' exome genotype extraction](https://github.com/comp-med/seer-pqtl-elgh/blob/81413cefd32520d036c53f88e8c2922db55546c0/05_fine_mapping/get_region_wes.sh)

## P230 · HDAC3 trio exomes

The authors report workflow v3.0.4 on hg38-aligned short-read exomes and six heterozygous de novo missense variants in six probands. Two were ascertained in Seoul, three through the Deciphering Developmental Disorders study and one at Boston Children's Hospital. Table 1 gives the cDNA and protein allele for all six, using NM_003883.4 and NP_003874.2. [Article and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/)

Projecting the spliced negative-strand coding sequence onto GRCh38 gave the published reference base and translated amino-acid substitution at all six sites. The complete 428-residue translation also matched the versioned RefSeq protein. All six coordinates lie within both the public calling and evaluation targets. None of the six exact cDNA substitutions appeared in the titles of the 70 records returned in the captured HDAC3 ClinVar gene query. The interpretation here rests on the article, genomic reference, and deposited sequence evidence. [RefSeq protein](https://www.ncbi.nlm.nih.gov/protein/NP_003874.2) · [Public reference snapshots](STUDY-REFERENCES.json)

**Figure S1 shows two families.** In the first proband the genomic trace marks Y (C/T) and both parents show C. In the second it marks R (A/G) and both parents show G. All four parental 21-base sequences match forward GRCh38 across the variant, and the proband mixtures match the two reported cDNA substitutions after strand conversion. The other four de novo relationships are author-reported. The public supplement provides figure images. Historical trio FASTQs, alignments, gVCFs and raw chromatogram files were unavailable for an independent calling run. The article directs additional data requests to the corresponding authors. [Supplementary Figure S1, page 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339613.1/mmc1.pdf)

## Reproduce the comparisons

Restore the 11 original public paper files with the command below. The restoration verifies each generation, size and SHA-256. Restore `genome.fa` and `genome.fa.fai` into the same directory using the two existing iGenomes GRCh38 generation pins. The comparison uses the chromosome sequences around the published variants. Historical full reference-bundle identity is unknown. Supply the original Broad calling and evaluation interval lists in `$BROAD_REFS`. The Python comparison requires openpyxl and SciPy. [Paper reference generations](STUDY-REFERENCES.json) · [GRCh38 FASTA and index generations](../nfcore-hic210-conda/P228-REFERENCE-GCS.json)

```bash
python tools/literature/warp_exome/study_references.py --restore docs/literature/warp-exome/STUDY-REFERENCES.json --sources "$PAPER_REFS"
python tools/literature/warp_exome/study_compare.py --sources "$PAPER_REFS" --broad-resources "$BROAD_REFS" --out "$NEW_STUDY_DIR"
```

The generated Picard interval lists represent the paper's variant footprints. Their one-based closed spans use the first published allele length. For anchored insertions or deletions, both strings can match the reference prefix. The exonic and HDAC3 sets have 418 and six distinct spans. For the imputed comparison, 598 IDs yield 594 distinct spans. Repeated associations and alternate alleles at the same coordinate remain represented in the association statistics. [Study comparator](../../../tools/literature/warp_exome/study_compare.py)

### WARP task results on released coordinates

| Coordinate set | WARP | Distinct spans | Overlapping sites out of 100,000 VerifyBamID markers | Original and Java scatter output |
|---|---|---:|---:|---:|
| P168 exonic leads | 3.0.0 | 418 | 19 | 29 shards |
| P168 imputed leads, separate comparison | 3.0.0 | 594 | 16 | 46 shards |
| P230 HDAC3 substitutions | 3.0.4 | 6 | 0 | 6 shards |

For both P168 sets, the native command matched the original task at all 100,000 counts and produced byte-identical selected BED, UD and mu resources. For all three sets, the native scatter reproduced every original interval in its original shard and matched the sequence dictionaries. The command requested 50 shards with no fixed band breaks. For these small, indivisible intervals Picard produced fewer than 50, which the native command reports in its warnings. The comparison excludes runtime-specific `@PG` records. [Six original-versus-native comparisons](STUDY-TASKS.json)

**No contamination estimate is available from the six HDAC3 loci.** The v3.0.4 original task returned exit 1 on the empty selection. The native command returned `FAIL2` with a diagnostic and published no partial matrix. For a participant-level estimate, use the actual assay targets and a corresponding original alignment. The successful P168 resource comparisons also measure coordinate overlap only. [WARP native modes](NATIVE.md)

To run the six task controls, restore the three Broad contamination resources alongside the two interval lists. Set `$WARP_ASSETS` to `src/main/resources/org/jlinalg/omics/warp-exome` and choose fresh output and task staging directories. Use Cromwell 85 and its qualified backend. The two original wrappers import the version-specific Broad workflow sources. [Original workflow setup](WORKFLOW.md) · [Comparison driver](../../../tools/literature/warp_exome/study_tasks.py)

```bash
for release in 3.0.0 3.0.4; do
  release_dir="$WDL_ROOT/direct-$release"
  mkdir -p "$release_dir"
  python -m zipfile -e "$WARP_ASSETS/$release.zip" "$release_dir"
  cp "$WARP_ASSETS/$release/scatter.wdl" "$WARP_ASSETS/$release/contamination-resources.wdl" "$release_dir/"
done
python tools/literature/warp_exome/study_tasks.py --study-inputs "$NEW_STUDY_DIR" --original "$WDL_ROOT" --config "$CROMWELL_CONFIG" --cromwell "$CROMWELL_JAR" --jar "$OMICS_JAR" --broad-resources "$BROAD_REFS" --scratch "$NEW_SCRATCH" --out "$NEW_RESULTS"
```
