# Screen lead variants for previous GWAS associations

The [metabolic biomarker study R034](https://doi.org/10.1038/s41586-024-07148-y) used gwasrapidd 0.99.14 to download NHGRI-EBI GWAS Catalog associations on 30 March 2023. It screened lead variants for previous trait and disease associations at a cutoff of 5 × 10⁻⁸.

**Check the release before interpreting results.** [EBI retired REST API v1 in August 2026](https://www.ebi.ac.uk/gwas/docs/programmatic-access/rest-api/). The native Java lookup can replay the original response format and query [REST API v2](https://www.ebi.ac.uk/gwas/docs/news/rest-api-v2-migration-guide/). New Catalog records and changed curation make a current query different from the study snapshot. A missing association in this screen does not establish novelty. PhenoScanner, FinnGen, LD proxies and other parts of the study are separate analyses.

## First run

Create a tab-separated file `leads.tsv` with one unique, lowercase rsID per row under `variant_id`. The paper identifies rs12916 as the HMGCR lead, rs191631370 as the TXNRD1 lead and rs73726535 as the NHLRC1 lead.

```text
variant_id
rs12916
rs191631370
rs73726535
```

**Only use live mode with IDs you may send to EBI.** It submits the rsIDs, one variant at a time. No R installation is required for the analysis.

```sh
java -jar omicsmatic-0.4.1.jar gwasrapidd lookup --input leads.tsv \
  --source live-v2 --out catalog
```

The request uses the EBI v2 association resource, 100 records per page, with a delay between requests. For large workloads consult [EBI's rate limits and bulk access guidance](https://www.ebi.ac.uk/gwas/docs/programmatic-access/rest-api/). The program checks page counts, query URLs, association identifiers and variant membership. A truncated run publishes no association table.

## Offline replay

Keep the response pages, recorded checksums and release details together. Check the SHA-256 digests in `pages.tsv` against the original receipt before reusing an archive. Replay does not access the network.

```sh
java -jar omicsmatic-0.4.1.jar gwasrapidd lookup --input leads.tsv \
  --source replay-v2 --archive catalog/pages --out replay
```

- **replay-v2** expects the saved files `rsID.0.json`, `rsID.1.json`, and so on. Keep the exact request URLs and page size from the live run.
- **replay-v1** expects one complete unpaginated `rsID/associations.json` response per requested variant under the archive directory. Use the raw legacy `singleNucleotidePolymorphisms/{rsID}/associations` format. Provide lead IDs matching those historical files. Available fields differ between API generations.

## Interpret the tables

- `leads.tsv` reports returned associations, hits, unassessable P values and page counts. A successfully queried variant can have zero associations.
- `associations.tsv` keeps the queried `variant_id` alongside the Catalog `association_id`. An interaction may appear under several leads. Counts refer to query–association pairs. The 17 legacy association columns match the original package’s association table on the tested fixtures. Unavailable fields use `NA`. Additional columns include the v2 study accession, PMID, reported traits, EFO terms, allele list and reported beta text when available. Fields ending in `_json` contain JSON arrays in quoted TSV columns.
- `hits.tsv` selects rows with `screen_pvalue` strictly below `--cutoff` (default `5e-8`). This follows Supplementary Table 5, column AH. Use `--inclusive true` to include the boundary. The original reported `pvalue` remains in the output. When available, the published mantissa and exponent give the decimal value for screening, including extreme results rounded to zero by the service. A missing or zero P value without recoverable components has `passes=NA` and is excluded from hits.
- `pages/` and `pages.tsv` retain the raw response bytes, query URLs, sizes in rows and SHA-256 digests. Keep these with `manifest.yaml`, `analysis-status.json` and `WARNINGS.md`.

**SKIP3** means a prerequisite is unavailable. Restore missing inputs or pages. If EBI is unavailable or rate-limits the request, retry later or replay a complete archive. Otherwise leave the run skipped.

**FAIL2** means the input or responses failed validation. Check unique rsIDs, page order and completeness, association links and P values. Do not combine pages from different releases. Correct the problem and use a fresh output directory.

## Reproduce the comparison

The [comparison record](literature/gwasrapidd/comparison.json) lists every v2 URL and checksum. On 16 December 2026 the three examples returned 425 associations across seven pages. Of these, 423 passed the strict cutoff and five had P values recovered from mantissa and exponent. One query returned no associations. The [Python verifier](literature/gwasrapidd/verify.py) independently checks identifiers, EFO and trait fields, allele lists, P values, lead summaries and threshold decisions using decimal arithmetic.

### Compare the paper with current curation

For HMGCR lead rs12916, [Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx) reports 98 different GWAS Catalog study accessions in AH2548. Its other 95 rows for that lead refer back to the same screen. All 98 were present among the 416 distinct accessions passing the current cutoff. The other 318 current accessions were absent from the published list. This comparison measures study overlap. Effect estimates and individual association records can differ. rs191631370 and rs73726535 appear in the paper’s UK Biobank comparison and have no lead entries in Table 5.

### Run the checks

Historical verification requires [gwasrapidd 0.99.14 from CRAN](https://cran.r-project.org/src/contrib/Archive/gwasrapidd/gwasrapidd_0.99.14.tar.gz) and its dependencies in the R library used by Rscript. The comparison used R 4.6.1 and the archived [concatenate 1.0.0](https://cran.r-project.org/src/contrib/Archive/concatenate/concatenate_1.0.0.tar.gz). The [R script](literature/gwasrapidd/original.R) calls the original decoder on the three saved v1 responses in the CRAN archive. All six rows agreed on the 17 association fields and the screen selected three hits. This exercises the decoder without calling the retired service.

With Java on PATH, Python 3.10 or later, and the R package installed, run from the repository root.

```sh
python -B docs/literature/gwasrapidd/verify.py build/cli/omicsmatic-0.4.1.jar \
  gwasrapidd_0.99.14.tar.gz /path/to/Rscript --pages catalog/pages
```

Add `--supplement 41586_2024_7148_MOESM6_ESM.xlsx` to check the published accession overlap. The verifier checks the workbook digest before reading it. Use `--live` in place of `--pages catalog/pages` to contact EBI again for the three published examples. The verifier checks the returned data. Compare the printed digests with the comparison record to determine whether it is the same snapshot.
