# Choose coding transcripts across whole genes

Use `vep-tools transcript-map` to assign a coding transcript to each gene from a complete [GENCODE annotation](https://www.gencodegenes.org/human/release_39.html). Then [select matching VEP consequences](vep-select.md) in a VCF. Both operations run locally in Java. They read supplied annotations and do not predict new consequences.

**Check genes.tsv and WARNINGS.md first.** Verify the assembly, release, transcript versions and gene coverage. A transcript can be absent from the annotations at one position and still be the target for the whole gene. Selecting a different transcript at that position changes the definition of the burden mask.

## Run

The two commands use separate, new output directories. The input GTF must cover complete genes. The VCF must retain full CSQ annotations with explicit ALLELE_NUM, Gene, Feature and BIOTYPE. Use the same identifier convention throughout.

```sh
java -jar omicsmatic.jar vep-tools transcript-map --input gencode.v39.annotation.gtf.gz --reference gencode-v39 --policy mane-canonical --out map
java -jar omicsmatic.jar vep-tools --select mane-canonical --transcripts map/targets.tsv --input annotated.vcf.gz --out consequences
```

* `--reference gencode-v39` compares the compressed file with the SHA-256 of the [official human GRCh38 v39 annotation](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_39/gencode.v39.annotation.gtf.gz). Verify the [publisher's checksums](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_39/MD5SUMS) when acquiring it. For other GTFs omit the option. The manifest records a digest but cannot establish completeness of a user export.
* `--ids exact` is the default. It preserves all versions. Use `--ids stable` only for unversioned VEP IDs from the same release. This strips the numeric version of versioned human ENSG and ENST IDs and preserves a trailing `_PAR_Y`. The audit keeps original IDs. Distinct versions that project to the same ID stop the analysis.
* Use `--select mapped` for maps built with APPRIS policies. It requires one resolved assignment per gene. It supports the optional six-term consequence mask. Keep the P194 and P210 score thresholds with their intended `mane-canonical` policy and [additional score fields](vep-select.md#optional-study-masks).

## How the fallback works

Read UTF-8 [GENCODE GTF](https://www.gencodegenes.org/pages/data_format.html), plain or gzip. Each transcript row must have one gene_id, transcript_id, gene_type and transcript_type. Only transcripts with both types equal to protein_coding compete. A repeated transcript ID, conflicting locus or inconsistent gene type fails. The resolver considers every transcript row for that gene, including non-adjacent rows. It reads repeated [tag attributes](https://www.gencodegenes.org/pages/tags.html) on transcript rows. Exon and CDS tags do not add candidates.

All four policies prefer a unique MANE_Select. If multiple transcripts share the winning priority, the gene is held as AMBIGUOUS. A lower priority cannot break a tie. For APPRIS use the smallest numbered appris_principal_1 through appris_principal_5 present. MANE_Plus_Clinical, APPRIS alternative grades and the basic tag do not qualify. Unnumbered or malformed principal grades require a compatible reference.

| Policy | Choice when MANE Select is absent |
| --- | --- |
| `mane-canonical` | Use Ensembl_canonical. |
| `mane-appris-canonical` | Prefer the best principal grade. Use Ensembl_canonical if no principal exists. |
| `mane-canonical-appris` | Prefer Ensembl_canonical. Use the best principal grade if the canonical tag is absent. |
| `mane-consensus` | Use a sole available source. If both are present, require the same unique transcript and record its APPRIS grade. Different unique choices yield DISAGREEMENT. |

`targets.tsv` contains gene, transcript and priority for SELECTED genes only. `genes.tsv` covers every gene appearing on a transcript row, including the original ID, candidate IDs, counts, best APPRIS grade and status. NO_CODING_TRANSCRIPT means none passed both type checks. NO_TARGET means eligible transcripts lacked a qualifying tag. Omitted genes and unselected alleles are unresolved for this operation. Do not count them as benign.

## Which study does this cover?

* [P194](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504349/#p0055) and [P210](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277689/#p0115) use MANE Select and GENCODE v39 canonical fallback. This implementation uses the MANE_Select tags present on that GTF. Confirm the authors’ MANE source and original assignments before attempting replication.
* [P152](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/#Par40) describes MANE with APPRIS or Ensembl fallback. Its gene regions used Ensembl 100. The ordering of the two fallback sources and tie handling are sensitivity choices here. GENCODE v39 corresponds to Ensembl 105. Do not assign that release or a specific fallback ordering to P152.
* [P127](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695653/#Par71) describes canonical transcripts. Use the existing `--select canonical` for a direct VEP flag selection. A gene-wide MANE preference would change that operation.

To audit a [five-predictor missense mask](missense-five.md), supply `--selected consequences/selected.tsv` to `missense-votes five`. Keep one call per allele and gene, ordered exactly as the selected annotations. Supply the actual predictor calls and cohort counts separately. A mismatched transcript stops the join.

## Validation

[The comparison](vep-transcript-map-validation.json) covers 244,939 transcript rows and 61,533 genes. Of these rows, 87,144 passed both coding checks. Seven coding transcripts outside protein-coding genes were excluded. Both exact and stable ID modes were checked independently for each policy.

| Policy | Selected genes | Top-grade ties held | Different unique choices held |
| --- | ---: | ---: | ---: |
| mane-canonical | 19,694 | 0 | 0 |
| mane-appris-canonical | 19,540 | 154 | 0 |
| mane-canonical-appris | 19,694 | 0 | 0 |
| mane-consensus | 19,446 | 154 | 94 |

The first row comprises 18,600 MANE Select assignments and 1,094 canonical fallbacks. Prioritizing APPRIS instead changed the transcript for 94 genes, held 154 and changed the priority label alone for 829. The separate downstream control uses synthetic VCF positions, alleles and consequences with the real candidate IDs for the 248 changed or held genes. These checks do not measure variant effects or reproduce participant-level analyses.

To repeat the full comparison, run these commands from the repository with Python 3.10+, Java 21, a fresh checks folder and the official compressed GTF.

```sh
for policy in mane-canonical mane-appris-canonical mane-canonical-appris mane-consensus
do
  for ids in exact stable
  do
    java -Xmx1152m -jar omicsmatic.jar vep-tools transcript-map --input gencode.v39.annotation.gtf.gz --reference gencode-v39 --policy "$policy" --ids "$ids" --out "checks/$policy-$ids" || exit 1
  done
done
python tools/literature/vep_selection/verify_transcript_map.py --gtf gencode.v39.annotation.gtf.gz --results checks
```

**If the command stops**, exit 3 means restore the missing input. Exit 2 means check the options, IDs, release checksum and GTF format. Correct the source and retry in a fresh directory. A completed map can have zero assignments. Do not use a header-only map for variant selection.
