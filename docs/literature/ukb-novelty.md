# Multi-ancestry GWAS lead variants and prior associations

Use these Java 17 commands for the variant-level meta-analysis in [Carss et al., R047](https://www.nature.com/articles/s41586-025-09272-9). The [Supplementary Methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describe how to merge regions and check prior results by trait. The existing [single-cohort procedure](catalog-20261220/README.md#uk-biobank-single-cohort-top-hits) applies different rules. For gene-level burdens use the [carrier workflow](ukb-carriers.md).

**Read WARNINGS.md and analysis-status.json.** Exit 3 means missing files. Restore the pinned inputs and retry. For exit 2 check the indicated record, headers, genome build and options. Always use a new output directory. Check NO_RESULT before continuing. A missing match in a reference subset cannot establish novelty. Record when each reference was collected and which studies were searched. The authors’ historical database snapshots and original trait mappings are unavailable.

## Select the sentinel in each region

```sh
java -jar omicsmatic-0.4.1.jar ukb-loci meta --input study/meta.tsv --out regions --no-config --no-log
```

Supply UTF-8 tab-separated text with the header `trait chrom pos id p` in that order. Use one-based positions, chromosomes 1–22, X or Y and raw P values. A `.gz` suffix selects gzip. Input rows can be unsorted. Use the same trait identifiers throughout. Include all available tested variants in the meta-analysis. The command starts after association statistics have been computed.

* Use P ≤ 5 × 10⁻⁸ and add 500 kb on each side. Lower bounds stop at zero. A sentinel candidate in chr6 positions 25,500,000 through 34,000,000 uses that entire block as its window. Two published intervals support replacing the usual flank at this boundary.
* Merge intersecting windows transitively within a trait and chromosome, including shared endpoints. Select the lowest P value in each merged region. For ties choose the smaller position and then the lexicographically first ID. Review tied rows in `members.tsv`. Supply scientific notation for very small probabilities. Exact decimal comparison retains exponents beyond the range of a double.
* Inspect `summary.tsv`, `members.tsv` and `loci.tsv`. The last contains trait, chromosome, interval bounds, sentinel position, ID and P, number of significant variants and an MHC indicator for regions containing at least one MHC-centred hit.

## Match sentinels to prior reports

```sh
java -jar omicsmatic-0.4.1.jar ukb-loci novelty --input leads/leads.tsv --mapping leads/mapping.tsv --efo refs/efo.obo --catalog refs/gwas.tsv --catalog-release 2025-03-27 --opentargets ot/hits.tsv --ot-release 26.12 --build GRCh38 --out checked --no-config --no-log
```

For your own analysis replace `leads/leads.tsv` with `regions/loci.tsv` or another table with `trait chrom pos id`. Provide a reviewed `trait term` mapping with one row per trait and ontology root. All coordinates must already be GRCh38. The build and release switches record your declarations. Use `--exclude-studies excluded.tsv` with a `study` column of exact accessions to remove the tested studies from both reference sets.

| Reference | Accepted input |
| --- | --- |
| EFO | Versioned OBO with named `is_a` links. Use live terms, for example EFO:0004340, EFO_0004340 or a corresponding ontology URI. |
| GWAS Catalog | Ontology-annotated association TSV with `CHR_ID`, `CHR_POS`, `SNPS`, `STUDY ACCESSION`, `P-VALUE` and `MAPPED_TRAIT_URI`. Comma-separated primary mappings expand to distinct terms. Background traits are excluded. |
| Open Targets | `hits.tsv` from the [public study adapter](../../tools/literature/ukb-novelty/opentargets.py), or a TSV with `chrom pos id study p term`, one row per lead and term. Use lead positions and lead P values. |

The search uses **±250 kb around the sentinel**, including both endpoints. It tests the mapped term and all descendants reachable through live named parent edges. When a hit descends from multiple mapped roots, the shortest path wins, then lexical root ID. The OBO procedure does not perform full OWL inference, synonym expansion or automatic obsolete-term replacement. Verify identifier drift between releases.

The authors require significant prior hits. The implementation uses the same inclusive 5 × 10⁻⁸ threshold as the meta-analysis. Check this assumption. Review `matches.tsv` for study, hit, P value, mapped root, child term, depth and absolute distance. `novelty.tsv` counts matching reference row–term pairs per sentinel and source. A study may be present in both sources. Counts do not represent independent studies. Read `skipped.tsv` and `summary.tsv` for unresolved terms, ambiguous positions and excluded studies. NO_MATCH_IN_INPUTS means only that the supplied rows produced no match.

## Check the published flags

```sh
java -jar omicsmatic-0.4.1.jar ukb-loci reported --input study/flags.tsv --out flags --no-config --no-log
```

Use `trait chrom pos id gwas_novel ot_novel` with binary flags. Both must be 1 to classify a lead as novel in the supplied data. The combined count in `reported.tsv` is 4,760 of 28,674 for [Table S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM4_ESM.xlsx). This calculation uses the authors’ flags.

## Reproduce the comparisons

Run from the project root with Python 3.11 or newer and fresh destinations. Replace executable and JAR paths. Prepare `refs/` with the original Table S9 workbook named `41586_2025_9272_MOESM4_ESM.xlsx`, the [27 March 2025 GWAS Catalog associations](https://ftp.ebi.ac.uk/pub/databases/gwas/releases/2025/03/27/gwas-catalog-associations_ontology-annotated.tsv) as `gwas.tsv`, [EFO 3.76.0](https://github.com/EBISPOT/efo/releases/download/v3.76.0/efo.obo) as `efo.obo` and the pinned Open Targets `capture.zip`. The study check needs only the workbook. The following commands prepare the example inputs used above.

```sh
python tools/literature/ukb-novelty/study.py --java /path/to/java --jar omicsmatic-0.4.1.jar --refs refs --out study.json --examples study
python tools/literature/ukb-novelty/opentargets.py --replay refs/capture.zip --out ot
python tools/literature/ukb-novelty/control.py --java /path/to/java --jar omicsmatic-0.4.1.jar --refs refs --out controls.json --examples leads
python tools/literature/ukb-novelty/application.py --java /path/to/java --jar omicsmatic-0.4.1.jar --refs refs --flags study/flags.tsv --out application
```

To collect a fresh public [Open Targets Platform](https://platform.opentargets.org/) sample, run the adapter online. It retrieves six studies in this example. Review the release, pages and counts in the manifest and omissions in the audit before using results.

```sh
python tools/literature/ukb-novelty/opentargets.py --studies GCST002227 GCST002461 GCST90132671 GCST007269 GCST90020232 GCST90308733 --out fresh-ot
```

Use `fresh-ot/hits.tsv` and its actual release for a new analysis. For the pinned comparisons, copy `fresh-ot/capture.zip` to `refs/capture.zip` only if SHA-256 equals `27ab768d3ece6bbe45f7482d3b6ef8cbe613b679c6d0687b7650e9eb8946b44c`. Otherwise restore the original capture. Online responses can change. Release 26.12 returned 569 sets and 624 lead–term pairs. The independent check matched all 8,684 evidence rows at 14 test locations, including 4,025 descendant matches and 44 at exactly 250 kb.

**Interpret the validation within these limits.**

* Table S9 lists sentinels. Running the region procedure on these alone retained all 28,674 across 68 quantitative and 228 diagnosis traits. Only 3,547 intervals agreed exactly. The other 25,127 published regions extend farther. Recovering the original boundaries requires all contributing significant variants.
* For a separate comparison, we used the [Table S7 phenotype names](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM3_ESM.xlsx) to map X21001 and X23104 to BMI (EFO:0004340) and ldld to direct LDL cholesterol (EFO:0004611). We checked 1,424 published leads. Python and Java agreed on the per-source counts for each lead. The comparison in `application/comparison.tsv` includes seven leads labelled novel in S9 that matched the supplied references and 13 previously reported leads that had no match. These differences can reflect study coverage, dates and mapping choices. Do not change the authors’ flags based on this comparison.
