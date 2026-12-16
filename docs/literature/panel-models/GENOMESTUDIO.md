# GenomeStudio array calls and PLINK export

**Use `genomestudio plink-report` when you already have genotype calls.** It writes a PLINK PED and MAP in Java. Starting with array intensities requires a separate calling workflow. OmicsMatic has no GenCall implementation. Neither the GenomeStudio host nor its proprietary report plug-in ran in this comparison.

## Which study steps can I perform?

| Evidence | Authors' step | Current coverage |
|---|---|---|
| [P073, Asian Immune Diversity Atlas, supplement p. 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631754.1/41588_2024_2019_MOESM1_ESM.pdf#page=8) | The authors used PLINK Input Report 2.1.4 to export Global Screening Array v3 calls before quality control. The version refers to the plug-in. | Export prior calls. The [Japanese](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280974) and [Korean](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281106) GEO deposits point to controlled genotype data. The original call sets and export selections were unavailable. |
| [P168, Genes & Health](https://www.nature.com/articles/s41588-026-02697-6#Sec18) | The team trained and reviewed clusters in GenomeStudio 2.0 using 1,970 selected samples before applying them to the larger cohort. | `gentrain clusters` inspects stored EGT parameters. `gentrain review` displays supplied polar intensities. Automatic GenTrain training and manual cluster edits remain pending. |
| [R040, J-MICC/HERPACC, p. 30](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=30) and [JPHC, p. 32](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=32) | Both groups used GenomeStudio to call Illumina arrays. The [study reporting form](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf#page=1) lists 2.0.5 without attributing it to each cohort. The Japonica NEO arm used separate software. | Original calling remains pending. Obtain compatible called genotypes before attempting export. |
| [R042, Estonian Biobank, Note 3, p. 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM1_ESM.pdf#page=4) | GenomeStudio 2.0.4 called genotypes and produced PLINK files for three array generations. | Java covers the PED/MAP export step. The paper leaves the exact PLINK file type, plug-in version and settings unspecified. |

The [P186 FinnGen methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639076/) name GenCall and zCall for Illumina batches. `zcall` accepts supported prior calls and thresholds. It cannot supply the initial GenCall step. [P243](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/) used marker GenTrain scores of at least 0.7 and sample call rates of at least 95%. Use `gentrain qc` for supplied scores and rates. Both papers leave the GenomeStudio host unspecified. The [catalog](../catalog-20261215/tool-uses.tsv) separates the host, plug-in and algorithms.

## Export an existing report

Use long-form text or CSV, optionally compressed with gzip. Include `Sample ID`, `SNP Name`, `Chr`, `Position` and a matched pair of `Allele1 - Top` and `Allele2 - Top` columns. Provide one record per retained assay and marker, including explicit `-/-` no-calls as two dash fields. Assign distinct assay IDs to technical replicates.

```sh
java -jar omicsmatic.jar genomestudio plink-report --report FinalReport.txt.gz --out top
java -jar omicsmatic.jar genomestudio plink-report --report-list reports.txt --strand forward --map coordinates.map --fam scans.fam --exclude-markers omit.txt --out forward
```

- Choose a new output directory. Inspect `analysis-status.json` and any `WARNINGS.md` before using `genotypes.ped` and `genotypes.map`.
- TOP is the default. Forward requires both Forward allele columns. [Illumina explains the strand conventions](https://knowledge.illumina.com/microarray/general/microarray-general-reference_material-list/000003267). Confirm orientation against the intended reference assembly before combining datasets.
- Put one path per line in `reports.txt`, relative to the list or absolute. Supply a same-build four-column MAP if the report lacks coordinates. Without a MAP, genetic distances default to zero. The export follows first appearance of retained samples and markers.
- A six-column PLINK FAM selects matching sample IDs and supplies pedigree fields. Without it, each assay gets its own family with unknown parents, sex and phenotype. List any excluded markers explicitly, one ID per line.
- **Stop before BED import if `multiallelic-markers.tsv` appears.** Check marker identity, strand and assay consistency. The PED retains the calls, but PLINK 1 BED can encode only two alleles per marker.
- **SKIP3** means a prerequisite is missing. Restore the input or the full CLI with SQLite JDBC. **FAIL2** means the run failed. Check duplicate or missing assay–marker rows, partial allele pairs and conflicting coordinates. Correct the cause and rerun in a fresh directory.

## Reproduce the public control check

Run the [Python 3 verifier](../../../tools/literature/panel_models/genomestudio_check.py) from the repository root with the full CLI JAR. The verifier uses only the standard library. It downloads four files to temporary storage, checks their SHA-256 digests and reads the original allele columns independently. For offline use replace `--download` with `--data /path/to/GWASdata/inst/extdata` from the [pinned Bioconductor revision](https://github.com/bioc/GWASdata/tree/e2b1d2ba07377bcf1a21a6634ab45e4c1189c405/inst/extdata).

```sh
python tools/literature/panel_models/genomestudio_check.py --jar omicsmatic.jar --download --out hapmap-check
```

The [GWASdata](https://bioc.r-universe.dev/GWASdata/doc/manual.html) Human1M controls contain three legacy assay exports for two HapMap participants. The two technical replicates remain separate. The verifier compares ordered alleles, map coordinates, pedigree fields and row order. It writes `summary.json` after all checks pass.

| Check | Observed result |
|---|---|
| 3,300 markers × 3 assays | All 9,900 ordered pairs matched the corresponding source fields on each strand. Each export had 9,288 calls and 612 no-calls encoded as `0 0`. |
| Strand selection | TOP and Forward differed at 4,525 ordered pairs. Each export used its own source columns. |
| FAM intersection and two marker exclusions | All 6,596 retained pairs matched. A warning identified the excluded assay count. |
| Constructed controls | A triallelic site retained all alleles and produced a warning. Partial calls, duplicate pairs, an incomplete matrix and conflicting coordinates failed. A missing file skipped. No failed or skipped run published genotypes. |

A separate comparison decoded archived PLINK 1 binary output from these controls and matched 9,900 unphased pairs per strand by assay and marker, including no-calls. The controls predate plug-in 2.1.4. These checks establish export behavior on public data. Original cohort genotyping, GenomeStudio project settings and direct vendor output equivalence remain unverified.
