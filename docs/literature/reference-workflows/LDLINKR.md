# LDlink and LDlinkR in seven human genetics studies

The current catalog includes two LDlink papers and five LDlinkR papers. The forearm-fracture study P135 belongs to an earlier edition because its first publication was November 2, 2023. The offline comparisons use the 1000 Genomes Phase 3 GRCh37 release of May 2, 2013. Population codes identify the reference samples. Each estimate depends on the sample roster, assembly and variant identity. The articles sometimes leave those choices open.

**Before interpreting proxy matches** Review the P035 allele conflict and P072 population discrepancy below. Incomplete VCFs can verify named pairs only. Provide the full interval for a search for new proxies. Study-specific numerical verification is still pending for P182 and P237. No comparison uses participant genotypes from these articles.

## Offline commands

Use a jointly phased VCF from the relevant build, its matching IGSR sample panel and one marker per line in each text file. The examples assume an executable JAR called `omicsmatic.jar` and fresh output directories.

```sh
java -jar omicsmatic.jar ldlink pair --vcf chr3.vcf.gz --panel phase3.panel --pop CEU --genome-build grch37 --variants pair.txt --out pair
java -jar omicsmatic.jar ldlink matrix --vcf chr2.vcf.gz --panel phase3.panel --pop EUR --genome-build grch37 --variants leads.txt --out matrix
java -jar omicsmatic.jar ldlink plot --r2 matrix/r2.tsv --style r2 --out plot
java -jar omicsmatic.jar ldlinkr proxy --input chr4.vcf.gz --panel phase3.panel --population EAS --build grch37 --query rs4698412 --window 500000 --r2-gt 0.8 --out proxies
java -jar omicsmatic.jar ldlinkr hap --input chr13.vcf.gz --panel phase3.panel --population CEU+YRI --build grch37 --snps hap.txt --out haplotypes
```

For the first two examples use rs1009966 and rs1768208 for the pair, then rs753429, rs10200967, rs13403184, rs6733839, rs6431223 and rs116546951 for the P019 matrix. Use rs3, rs4 and rs148890987 for the haplotype example. The pair table contains full and display precision statistics. The matrix reports three decimal places. The proxy search uses an inclusive window on either side of the lead, keeps the lead and applies an initial raw r² floor of 0.01 to other markers. The additional `--r2-gt` cutoff applies to the displayed four-decimal r². A result at exactly the cutoff is excluded. Review the haplotype counts, reference alleles and sample count before interpreting low-frequency matches.

## Comparison with the articles

| Study and reported method | Check and limits |
|---|---|
| [P019](https://doi.org/10.1038/s41586-026-10836-6) LDlink for top BIN1 eQTLs in six brain cell classes | Supplementary Figure 12 supplies the marker labels and a color legend. The GRCh37 EUR matrix yielded 11 of 15 independent pairs inside the graphical resolution interval. The SVG check covers all 36 labeled cells. The paper leaves the service module, panel and release unspecified. European ancestry of the eQTL study motivated the comparison panel. |
| [P035](https://doi.org/10.1038/s41586-025-09820-3) LDlinkR 1.4.0 LDproxy for psychiatric GWAS annotation | [Deposited Tables 46 and 47](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx) supply 19,631 annotation rows across 267 index variants. At 503 EUR participants, 19,583 rows exceeded r² 0.6. The remaining 48 rows refer to one unresolved pair, rs62057143 and rs576687444. The workbook insertion and the single nucleotide reference variant conflict. Keep them unresolved. |
| [P072](https://doi.org/10.1038/s41588-023-01584-8) LDlinkR 1.1.2 for absent lead SNPs | [Table 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786718.1/41588_2023_1584_MOESM4_ESM.xlsx) lists 464 rows. Of these, 358 matched the labeled reference to four decimals. All 106 discrepancies occur in the European random-effects block and match East Asian reference values. The two 128-row blocks differ only in their population labels. Preserve the source labels and request the original queries before interpreting that difference. PESCA supplied the posterior model. |
| [P130](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549054/) LDlinkR 1.2.3 near known Alzheimer’s disease loci | The EUR estimate for rs7247551 and rs5117 was 0.00278, consistent with the reported r² below 0.01. The proxy table omits this pair, so the haplotype table supplies an independent check. The other two r² estimates, 0.95493 and 0.86257, differ from 0.96 and 0.84 at the printed precision. |
| [P182](https://doi.org/10.1016/j.ajhg.2024.10.019) LDlinkR 1.3.0 for osteoarthritis instruments | The authors looked up proxies in a European reference. [Table S12](https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc13.csv) contains 2,282 summary rows without rsIDs. Direct comparison needs the unavailable instrument and proxy list, reference build, threshold and interval. |
| [P237](https://doi.org/10.1016/j.ajhg.2026.02.014) LDhap to assist manual phasing | Population frequencies support manual review. Inferring the phase of an individual trisomic genotype needs study-specific evidence. As numerical controls, the two LDlinkR vignette examples reproduced all six haplotype counts over 414 and 198 chromosomes. |
| [P243](https://doi.org/10.1016/j.ajhg.2024.05.017) LDlink in frontotemporal dementia | The article specified GRCh37 and CEU. Applying that same selection to [Table S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC11267522.1/mmc1.pdf), which leaves the panel open, reproduced all 30 printed D′ and r² coefficients over 13 unique pairs. Four chromosome matrices gave 194 D′ and r² cells matching independent phased allele counts. |

The P035 and P072 comparisons used 531 distinct study queries and the original released coordinates. The P072 comparison included all 264 population and lead combinations. At the strict cutoff of 0.8, 398 rows passed and 66 were absent as expected on the labeled panel. Separate searches of complete ±500 kb intervals returned 10 qualifying records for rs4698412 in EAS and 6 for rs59738370 in EUR, including leads. These tests distinguish a lookup at submitted positions from a full regional search.

## Reproduce the offline checks

The [study checker](../../../tools/literature/reference_workflows/ldlinkr_check.py) uses Python 3.10 or newer and Java. The [target list](../../../tools/literature/reference_workflows/ldlinkr_targets.json) gives the GRCh37 positions, marker identities, P019 digitized legend intervals and P243 printed values. For P019, the legend intervals cover the nearest color stops and one adjacent stop on either side in the [published vector figure](https://pmc-oa-opendata.s3.amazonaws.com/PMC13600940.1/41586_2026_10836_MOESM4_ESM.zip). The intervals measure the resolution of the color scale. They have no sampling interpretation.

For each chromosome listed under `regions`, supply a gzip VCF named `chrN.vcf.gz` in the reference directory. Select the listed one-based positions from the corresponding [1000 Genomes release](https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr2.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz), substituting the relevant chromosome for chr2. Keep the VCF header and all samples. The check uses 39 public markers on seven chromosomes. It independently reconstructs the phased 2 × 2 tables with exact integer marginals and checks the reported matrix rounding. Save the matching [2,504-sample panel](https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel) as `phase3.panel` in the same directory.

```sh
python3 tools/literature/reference_workflows/ldlinkr_check.py --jar omicsmatic.jar --reference phase3 --out checked
```

For the P035 and P072 workbook checks use the three source files linked in the table as `P035.xlsx`, `P072.xlsx` and `P182.csv`. The fresh independent comparison used Python 3.12 with NumPy 2.2.6. Rebuilding the public VCF slices requires tabix with HTTPS support. The commands below use the repository root and a new working directory. The [lead lookup](../ldlinkr/P035-LEAD-COORDINATES.json) records GRCh37 coordinates for leads missing from the P035 annotations.

```sh
T=tools/literature
mkdir audit
python3 "$T/ldlinkr_study_sources.py" --p035 P035.xlsx --p072 P072.xlsx --p182 P182.csv --out audit/source.json
python3 "$T/ldlinkr_study_inputs.py" --paper P035 --workbook P035.xlsx --grch37-lookup docs/literature/ldlinkr/P035-LEAD-COORDINATES.json --out audit/P035-rows.tsv
python3 "$T/ldlinkr_study_inputs.py" --paper P072 --workbook P072.xlsx --out audit/P072-rows.tsv
python3 "$T/ldlinkr_study_reference.py" --rows audit/P035.tsv audit/P072.tsv --work audit/reference --out audit/sites.vcf.gz
for study in P035 P072
do
  python3 "$T/ldlinkr_study_compare.py" --rows "audit/$study-rows.tsv" --reference audit/sites.vcf.gz --panel phase3/phase3.panel --out audit/direct
done
python3 "$T/ldlinkr_p072_windows.py" --windows audit/windows --fetch --panel phase3/phase3.panel --out audit/direct
python3 "$T/ldlinkr_study_package.py" --jar omicsmatic.jar --jar-sha256 "$(sha256sum omicsmatic.jar | cut -d' ' -f1)" --reference audit/sites.vcf.gz --panel phase3/phase3.panel --windows audit/windows --independent audit/direct --comparisons audit/direct --out audit/packaged
```

Check `PACKAGED-STUDY-QUERIES.json` for 531 queries and zero failed queries and mismatches. Inspect `P072-PACKAGED-WINDOWS.json` separately. The package checker pins the compressed coordinates file to SHA-256 `9249d2104134475aae44dd690baa297f065352740c6536280944be09bbf79f66`. If the digest differs, verify tabix records, ordering, release and compression before comparing results. Use a clean output directory after a failed retrieval. The publication checks used previously downloaded, checksum-verified slices.

## Original software and service limits

**Live NIH requests skipped.** The `ldlink pair-service`, `ldlink matrix-service`, `ldlinkr proxy-original` and `ldlinkr hap-original` operations require a [personal NIH LDlink token](https://ldlink.nih.gov/?tab=apiaccess). Supply it privately through `LDLINK_TOKEN` only for an approved live workflow. Live calls transmit the submitted variant identifiers and analysis settings. Keep credentials out of commands, project files and shared logs. Select the R release with `--runtime-version` and its library directory with `--r-library`.

The [offline package comparison](../../../tools/literature/ldlinkr_original_controls.py) exercises the unmodified R functions with local published example responses. Across versions 1.1.2, 1.2.3, 1.3.0 and 1.4.0, the adapter matched the direct R output for both LDproxy and LDhap. Seven checks cover missing credentials, package mismatch, unavailable service, denial and invalid responses. Historical service results remain unavailable. The following uses a POSIX shell and a permitted R installation with httr, testthat and the packages required by each release. The setup command downloads checksum-pinned GPL package sources from CRAN.

```sh
python3 tools/literature/ldlinkr_original_setup.py --stage local-r
python3 tools/literature/ldlinkr_original_controls.py --stage local-r --jar omicsmatic.jar --out offline-checks
```

**SKIP3** means a required input or runtime is unavailable. Supply the missing reference files, install the named edition in a permitted R library, or switch to the local phased reference. **FAIL2** means an input, response or calculation failed validation. Verify build and coordinates, ensure panel membership matches VCF columns, resolve duplicate identifiers and rerun in a new directory. Check `WARNINGS.md` even after successful completion. Missing markers and undefined LD must remain explicit.
