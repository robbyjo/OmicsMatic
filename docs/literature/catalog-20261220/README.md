# Omics and GWAS tools in 250 papers

The December 20, 2026 UTC edition covers 66 primary articles from *Nature*, 104 from *Nature Genetics* and 80 from the *American Journal of Human Genetics*. Eligibility uses the first publication date, December 20, 2023 through December 20, 2026 inclusive. The selected papers span December 20, 2023 through October 2, 2026. This is a dated selection of primary studies. It will need another update as the cutoff moves.

| File | Contents | How to join |
| --- | --- | --- |
| [Papers](papers.tsv) | 250 distinct DOIs, with first publication, authors, journal, PMID and PMC links | `paper_id` |
| [Reported uses](tool-uses.tsv) | 4,261 uses across 3,874 distinct paper and tool pairs | `paper_id` and `tool_id` |
| [Additional release evidence](version-evidence.tsv) | 153 citations, including 65 that supplement blank primary versions | `observation_row` counts data rows in this edition from one |
| [Implementation status](implementation-status.tsv) | 1,014 labels including methods, runtime environments and reference resources | `tool_id` |

The index counts a label once even when multiple releases or operations were reported. It lists 484 labels with tested native Java operations and 388 with tested upstream adapters. Of these 872 paths, 867 are published and [five await publication](../public-source-backlog-20261220.tsv). Another 23 labels refer to validated families. Of the current labels, 18 lack implementations and 17 require review. A tested operation does not establish equivalent support for every application of a tool. Inspect [command prerequisites](../omics-catalog.md) before running a study analysis.

## What changed

[Whole-genome sequencing of 490,640 UK Biobank participants](https://pmc.ncbi.nlm.nih.gov/articles/PMC12443626/) is R047. It contributed 98 observations for 62 distinct labels and 31 additional version citations. The [methods supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) identifies operations and stage-specific versions. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM2_ESM.pdf) supplies a second source for releases. The version list alone cannot establish a specific operation. For example, the exome and genome analyses used different DRAGEN versions. The array conversion used PLINK 1.9, separate from LD pruning and PLINK 2 file concatenation. Where the reporting summary lists only a general version, check the specific stage first.

P017 first appeared on December 18, 2023. Its 11 observations and three supplementary citations remain in the [December 15 edition](../catalog-20261215/README.md). The other 249 papers retain their identifiers, 4,163 observations and 122 citation links. Removing P017 from the current selection moves Alistat, ETE3, FastTree, HyPhy and Prokka out of this index. Their code and previous records remain available subject to the earlier publication status. This edition adds top-hit selection, array VCF compression and indexing, and structural variant site merging.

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
