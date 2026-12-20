# Omics and GWAS tools in 250 papers

The December 20, 2026 UTC edition covers 66 primary articles from *Nature*, 104 from *Nature Genetics* and 80 from the *American Journal of Human Genetics*. Eligibility uses the first publication date, December 20, 2023 through December 20, 2026 inclusive. The selected papers span December 20, 2023 through October 2, 2026. This is a dated selection of primary studies. It will need another update as the cutoff moves.

| File | Contents | How to join |
| --- | --- | --- |
| [Papers](papers.tsv) | 250 distinct DOIs, with first publication, authors, journal, PMID and PMC links | `paper_id` |
| [Reported uses](tool-uses.tsv) | 4,261 uses across 3,874 distinct paper and tool pairs | `paper_id` and `tool_id` |
| [Additional release evidence](version-evidence.tsv) | 153 citations, including 65 that supplement blank primary versions | `observation_row` counts data rows in this edition from one |
| [Implementation status](implementation-status.tsv) | 1,014 labels including methods, runtime environments and reference resources | `tool_id` |

The index counts a label once even when multiple releases or operations were reported. It lists 481 labels with tested native Java operations and 388 with tested upstream adapters. Of these 869 paths, 864 are published and [five await publication](../public-source-backlog-20261220.tsv). Another 23 labels refer to validated families. Of the current labels, 19 lack implementations and 19 require review. A tested operation does not establish equivalent support for every application of a tool. Inspect [command prerequisites](../omics-catalog.md) before running a study analysis.

## What changed

[Whole-genome sequencing of 490,640 UK Biobank participants](https://pmc.ncbi.nlm.nih.gov/articles/PMC12443626/) is R047. It contributed 98 observations for 62 distinct labels and 31 additional version citations. The [methods supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) identifies operations and stage-specific versions. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM2_ESM.pdf) supplies a second source for releases. The version list alone cannot establish a specific operation. For example, the exome and genome analyses used different DRAGEN versions. The array conversion used PLINK 1.9, separate from LD pruning and PLINK 2 file concatenation. Where the reporting summary lists only a general version, check the specific stage first.

P017 first appeared on December 18, 2023. Its 11 observations and three supplementary citations remain in the [December 15 edition](../catalog-20261215/README.md). The other 249 papers retain their identifiers, 4,163 observations and 122 citation links. Removing P017 from the current selection moves Alistat, ETE3, FastTree, HyPhy and Prokka out of this index. Their code and previous records remain available subject to the earlier publication status. This edition adds one native operation.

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

## Reproduce the audit

[review.json](review.json) pins the four PMC files for R047, section and paragraph locators, hashes, paper metadata and extra version citations. Article paragraph numbers refer to one-based paragraph order within the JATS body or back matter. Word ordinals include all paragraphs in document order, including table cells and empty paragraphs. Reporting summary pages were checked visually. The script confirms the PDF hashes and the selected XML and Word paragraph hashes. Review interpretation and visual transcriptions against the cited pages.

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
