# Select VEP transcripts and classify coding variants in Java

[Pick one VEP annotation](vep-pick.md) using the ranking rules of nine Ensembl releases. Use `vep-tools --select pick --release 87` for the P136 per-variant rule. This separate selector includes noncoding transcripts by default.

Use `vep-tools --select` on complete VEP annotations. The command processes one variant row at a time, retains the original CSQ text and separates alternate alleles using `ALLELE_NUM`. It needs Java and the annotated input. Use the [original VEP workflow](../vep-tools.md) to produce new annotations.

**Check the transcript policy before using the results.** A MANE assignment for a gene may have no overlap at a particular position. A gene-wide map and a choice made only among overlapping annotations can therefore give different results.

[Build a gene-wide transcript map from GENCODE](vep-transcript-map.md) for P194 and P210, or compare explicit APPRIS and Ensembl fallback choices for P152. Inspect held genes before selection. A locally overlapping transcript cannot replace an assignment elsewhere in the gene.

## Input and examples

Use UTF-8 VCF, plain or gzip compressed. Require a CSQ format header with `Allele`, `Consequence`, `Gene`, `Feature_type`, `Feature`, `BIOTYPE` and `ALLELE_NUM`. Each CSQ entry needs an explicit one-based alternate-allele number, including entries for indels. Keep full transcript annotations. Input already reduced by a summary, pick or other transcript filter cannot recover discarded alternatives. The operation uses `Feature_type=Transcript` and `BIOTYPE=protein_coding` and requires nonmissing gene and transcript IDs for selection.

```sh
java -jar omicsmatic.jar vep-tools --select canonical --input annotated.vcf.gz --mask six-term --out canonical
java -jar omicsmatic.jar vep-tools --select worst --group allele --input annotated.vcf.gz --out ranked
java -jar omicsmatic.jar vep-tools --select mane-canonical --transcripts targets.tsv --input annotated.vcf.gz --out mapped
```

Add `--original unannotated.vcf` to audit the paired input. The check covers the original row order, alleles, sample and genotype columns and non-CSQ INFO. Every run needs a new output directory. Omit global config and logging switches for this dedicated command.

| Selection | Required information | Which records survive |
| --- | --- | --- |
| `canonical` | `CANONICAL` | Every eligible record marked `YES` |
| `mane` | `MANE_SELECT` | Every eligible record with a MANE Select identifier |
| `mane-canonical` | `--transcripts targets.tsv` | The exact gene and transcript pair assigned by the map. A MANE assignment takes precedence throughout the gene. |
| `mapped` | `--transcripts targets.tsv` | Exactly one resolved assignment per gene from the [map builder](vep-transcript-map.md). MANE, GENCODE canonical and numbered APPRIS priorities are accepted. |
| `brava` | `MANE_SELECT` and `CANONICAL` | The first MANE record or, if absent, the first canonical record per input row, alternate allele and gene before its first period |
| `worst` | `--group allele` or `--group allele-gene` | All transcripts tied at the lowest Ensembl consequence rank, across coding genes or within each exact gene |

For MANE, blank, `.` and `NA` denote missing values. Canonical flags accept `YES` or those absence markers. BRaVa grouping preserves versioned IDs in `Gene` and reports the grouping key in `group_gene`. Supply unique variant rows when comparing with the [BRaVa script](https://github.com/BRaVa-genetics/variant-annotation/blob/d3cf8d87d0c48b0ab66c11c59d5d60b5bed147c4/SAIGE_annotations/scripts/brava_create_annot.py#L207-L236), which groups on its supplied variant ID. Java keeps distinct input rows separate.

For `mane-canonical` use a complete, release-matched tab-separated map in the [split-vep format](../bcftools-studies.md). This example uses artificial identifiers.

```tsv
gene	transcript	priority
G	T1	GENCODE_CANONICAL
G	T2	MANE_SELECT
H	T3	GENCODE_CANONICAL
```

At a position overlapping only T1, this map gives no selected record for G. H can use T3 because it has no MANE assignment. Gene and transcript versions must match exactly. Conflicting assignments at a priority fail. Missing map genes stay unmatched.

For `worst`, a compound consequence is split on `&`. The output preserves the full term list and records all distinct minimum-rank terms in their input order. Equal ranks can have different IMPACT labels. The [Ensembl Variation API 105 rank table](https://github.com/Ensembl/ensembl-variation/blob/release/105/modules/Bio/EnsEMBL/Variation/Utils/Constants.pm) has the same 40 term ranks in the checked 106 and 108 sources. Other releases need verification. Unknown terms stop ranked or mask analysis. These modes do not implement [VEP's full pick order](https://www.ensembl.org/info/docs/tools/vep/script/vep_other.html).

## Optional study masks

`--mask six-term` flags any selected transcript with stop gained, start lost, stop lost, frameshift, splice donor or splice acceptor consequences. [P127](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695653/) and [P152](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/) used these six terms. For P152 supply the study's transcript assignments separately. Its MANE, APPRIS and Ensembl annotation choices are not inferred from the six terms.

For score-based classification, use a complete MANE and GENCODE v39 map with `--select mane-canonical`. Provide the following additional CSQ columns on the same gene, allele and transcript as the consequence.

* `LoF` contains LOFTEE `HC`, `LC` or a missing value.
* `REVEL` and `CADD_PHRED` contain scalar scores. Include the study's separately annotated indel scores where applicable.
* `DS_AG`, `DS_AL`, `DS_DG`, `DS_DL` contain the matching gene's four SpliceAI v1 delta scores. Supply gene-matched values explicitly. No plugin is run and no site-wide score is copied between genes.

```sh
java -jar omicsmatic.jar vep-tools --select mane-canonical --transcripts targets.tsv \
  --input scored.vcf.gz --mask p194 --out study194
java -jar omicsmatic.jar vep-tools --select mane-canonical --transcripts targets.tsv \
  --input scored.vcf.gz --mask p210 --out study210
```

| First applicable category | [P194](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504349/) | [P210](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277689/) |
| --- | --- | --- |
| `PLOF` | LOFTEE HC | LOFTEE HC |
| `DAMAGING` | LOFTEE LC, maximum delta ≥0.2, or a listed altering consequence with REVEL ≥0.773 or CADD ≥28.1 | LOFTEE LC, maximum delta ≥0.5, REVEL ≥0.773 or CADD ≥28.1 |
| `OTHER_MISSENSE` | Remaining listed altering consequences | Remaining listed altering consequences |
| `SYNONYMOUS` | Synonymous with maximum delta <0.2 | Synonymous with maximum delta <0.2 |
| `OUTSIDE` | No applicable category | No applicable category |

Listed altering consequences are missense, start lost, stop lost, in-frame insertion and in-frame deletion. The P210 score branch follows the paper's unqualified thresholds. A sufficiently high supplied score can qualify another consequence. The newer BRaVa software uses separate splice labels. Its selection comparison covers transcript choice only.

**Treat `UNRESOLVED` separately.** This implementation requires LOFTEE on stop gained, frameshift and essential donor or acceptor calls before assigning a lower category. A single high splice delta suffices, while a negative splice decision requires all four values. To exclude a qualifying score, require CADD wherever its threshold applies and REVEL on missense variants. For other consequences, REVEL is used if supplied. These are explicit rules for incomplete data. Blank, `.` and `NA` denote missing scores. Nonfinite values, multivalued fields and scores outside the allowed range fail on selected annotations.

## Read the result

* `selected.tsv` preserves the original variant fields needed for identification, annotation index, exact CSQ block, and the selection and mask evidence. It contains one row per selected annotation. Count distinct alleles within the intended gene before burden testing. Check repeated rows and ties.
* `audit.tsv` records every annotation with its decision and one additional row for each ALT without annotations. Review excluded records before treating a selection as complete. Neither unselected nor unannotated alleles imply a benign effect.
* `manifest.yaml` records source and output hashes, counts and options. Review `analysis-status.json` and any `WARNINGS.md`. Keep outputs private where the input could identify participants.
* **Exit 3 means skipped.** Restore the named VCF or transcript map and retry. **Exit 2 means failed.** Correct the schema, data or options. Use a fresh output directory. A late malformed record withholds both tables.

Caps are 10 million variant rows, 100 million CSQ records, 100,000 CSQ records per row, 8,388,608 characters per line and 34,359,738,368 decoded characters across the VCF inputs. If necessary, partition at complete variant boundaries and retain the full transcript map.

## Reproduce the checks

[Results and source hashes](vep-select/RESULTS.json) cover all 1,600 ordered term pairs, four archived VEP control outputs, the two mask definitions, selection and rollback. The [R010](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513840/) use case motivates severity across coding transcripts. Study analyses also require the correct input transcripts, plugins, QC, frequencies, genotypes and statistical tests. The synthetic checks do not establish any cohort association or clinical interpretation.

For other studies in the catalog, [P159](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525179/) and [R044](https://pmc.ncbi.nlm.nih.gov/articles/PMC13489957/) motivate filtering canonical records. [P136](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525193/) used the original VEP pick algorithm. Use that adapter with a qualified runtime when the full pick order is needed. [R009](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513836/) prioritizes severity with coding and additional locus filters. [R022](https://pmc.ncbi.nlm.nih.gov/articles/PMC11634775/) uses the worst consequence across transcripts. Confirm the transcript universe for each analysis because this selector always restricts eligibility to coding transcripts.

Use Python 3.10+, Java 21 and the repository fixtures. Place the unmodified Ensembl Variation `modules/Bio/EnsEMBL/Variation/Utils/Constants.pm` files under `TABLES` as `Constants-105.pm`, `Constants-106.pm` and `Constants-108.pm` from releases [105](https://github.com/Ensembl/ensembl-variation/blob/release/105/modules/Bio/EnsEMBL/Variation/Utils/Constants.pm), [106](https://github.com/Ensembl/ensembl-variation/blob/release/106/modules/Bio/EnsEMBL/Variation/Utils/Constants.pm) and [108](https://github.com/Ensembl/ensembl-variation/blob/release/108/modules/Bio/EnsEMBL/Variation/Utils/Constants.pm). The second check needs the linked unmodified BRaVa Python script. The verifiers check the upstream source hashes and require new report paths.

```sh
python tools/literature/vep_selection/verify.py --java JAVA --jar JAR --constants TABLES --out selection.json
python tools/literature/vep_selection/check_brava.py --java JAVA --jar JAR --script brava_create_annot.py --out brava.json
```
