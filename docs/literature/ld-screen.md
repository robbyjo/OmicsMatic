# Screen QTL and GWAS markers for linkage disequilibrium

Use `vcftools ld-screen` to find pairs of markers in high linkage disequilibrium (LD) between two sets of associations. The command reads a local VCF and uses native Java. The original VCFtools executable is optional for independent comparisons. Use `vcftools ld-pairs` for an explicit list of distinct pairs.

**Review `WARNINGS.md` and `markers.tsv` before interpreting links.** An unresolved marker, an invariant genotype vector or a conflict between phase sets gives no evidence of low LD. Direct overlaps are listed separately from measured correlations. Confirm the reference assembly, ancestry, sample list and marker identities. Keep individual genotypes and sample lists private.

## Run a screen

Build with `./gradlew executableJar` or `gradlew.bat executableJar`. Prepare plain or gzipped tab-separated files with headers. Do not quote fields. The first two files can contain multiple labels per ID. Identical ID and label combinations count once.

| Option | Columns | Example |
|---|---|---|
| `--queries` | `ID`, `EVENT` | `rs2335521` and `XAB2 intron retention` |
| `--targets` | `ID`, `TRAIT` | `rs4134826` and `Resistin levels` |
| `--reported` (optional) | `ID1`, `ID2`, `ROW` | `rs2335521`, `rs4134826` and `7094` |
| `--keep` (optional) | One unique sample ID per line without a header | An authorized, matched donor subset |

```sh
java -jar build/cli/omicsmatic-0.4.1.jar vcftools ld-screen --input panel.vcf.gz --queries queries.tsv --targets targets.tsv --mode both --window-bp all --min-r2 0.8 --reported reported.tsv --out scan --no-config --no-log
```

Each ID must match a single VCF record. The matcher recognizes semicolon-separated aliases in the VCF. It checks requested records and uses literal marker IDs, without coordinate conversion, strand alignment or rsID remapping. Filter the panel for quality and normalize alleles before running. The reader requires diploid biallelic hard calls and A/C/G/T sequence alleles. Missing genotype pairs are excluded per pair. Partial calls and malformed genotypes stop analysis. Missing or ambiguous IDs, multiallelic records and unsupported alleles appear in `markers.tsv`. Repeated requested records at the same position with identical REF and ALT are ambiguous.

- Choose `genotype` to correlate alternate allele dosages. Choose `haplotype` to correlate alleles on corresponding phased chromosomes. Use `both` to test each estimator. Both phase-aware modes require phased nonmissing genotypes. Check the phase convention before use. Conflicting [VCF phase sets](https://samtools.github.io/hts-specs/VCFv4.3.pdf) in any double heterozygote prevent that pair's haplotype estimate. Absent phase sets on both sides assume common phase. A phase set on only one side is treated as a conflict.
- Set `--window-bp` explicitly to a nonnegative distance or `all`. The screen includes both window edges and never compares different chromosomes. The input can be unsorted. Requested genotype arrays and the target position index occupy memory. The number of tests grows with the number of candidates inside each window.
- The default is **strictly greater than 0.8**. Use a decimal from 0 to 1 for `--min-r2`. The comparison uses the unrounded squared correlation and checks boundary cases with exact integer sufficient statistics. A value equal to the cutoff fails. Use the flags when rounding obscures a distinction. `both` includes links passing either estimator. Check the individual flags before choosing a result.

## Interpret output

| File | Meaning |
|---|---|
| `markers.tsv` | Resolution status, matched locus and counts of event and trait labels for each distinct requested ID. |
| `queries.tsv` | Each query's tested pairs, LD hits, direct overlaps, exclusions by distance, chromosome and availability, and phase-only skips. A tested pair can still have undefined R². |
| `links.tsv` | One row per retained ordered pair. `ld` denotes a measured link. `same_id` and `alias` denote the same VCF record, without any calculated R². `N_INDV` counts complete people. Haplotype observations number twice that count. |
| `event-traits.tsv` | Candidate combinations of distinct supplied labels for each retained pair. This is a many-to-many join. Never use its row count as a count of published associations. |
| `reported.tsv` | Only when `--reported` is supplied. Each input occurrence retains its source row. Join to the source on that row to recover original groups, trait, gene and PMID. `below` means no available estimator exceeded the cutoff. Check for `NA` flags. |
| `pairs.tsv` | Optional with `--write-all true`. Includes every resolved pair within the window. Allow space for large outputs. |
| `manifest.yaml` | Analysis parameters, digests, sample size and summary counts. |

A missing file exits with **SKIP3**. Restore the named input and retry. **FAIL2** means malformed data, invalid options or a failed operation. Correct the cause and use a new directory. An empty successful screen can reflect a lack of panel coverage. Inspect the warnings and exclusions before drawing conclusions.

## P193 and the public evidence

[Park and Xing](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808957/) compared intron-retention QTLs with GWAS Catalog SNPs using GTEx genotypes and a strict R² threshold of 0.8. Their report does not establish the VCFtools mode, exact donor subset or a distance limit. Use the [retention workflow](retention-qtl.md) to obtain query markers from supplied tissue data. Resolve the identifiers to an appropriate panel before screening.

The optional Python 3.11+ helper checks the checksum of [Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/mmc3.xlsx) and creates the screen inputs and a source-row lookup. It splits only the list of query SNPs. It leaves the grouped intron and gene strings intact. Supply the original workbook and a fresh destination.

```sh
python3 tools/literature/ld_screen/prepare.py P193-mmc3.xlsx inputs
java -jar build/cli/omicsmatic-0.4.1.jar vcftools ld-screen --input P193-S2-rsid.vcf.gz --queries inputs/queries.tsv --targets inputs/targets.tsv --reported inputs/reported.tsv --mode both --window-bp all --out review --no-config --no-log
```

The 7,202 rows contain 1,369 grouped event labels and 1,229 trait labels. Expansion gives 18,506 occurrences of 10,688 distinct ordered pairs, including 673 direct marker identities. The workbook contains selected associations and omits numeric LD. Screening these lists cannot reconstruct the original GWAS Catalog search.

The independent [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3) XAB2 region resolves nine markers and **eight reported pairs** in row 7094. The other **18,498 occurrences are unavailable** in this panel. The [measured results](ld-screen/RESULTS.json) include the two assembly checks. The GRCh37 and remapped GRCh38 extracts represent the same donors. They are not independent replication cohorts.

| Phase 3 group | People | Dosage passes out of 8 | Phased passes out of 8 |
|---|---:|---:|---:|
| All | 2,504 | 4 | 3 |
| AFR | 661 | 0 | 0 |
| AMR | 347 | 5 | 5 |
| EAS | 504 | 5 | 5 |
| EUR | 503 | 8 | 8 |
| SAS | 489 | 0 | 0 |

Across all 2,504 individuals, rs2335521 and rs4134826 give 0.813291 by dosage and 0.798597 by haplotype. Only the dosage estimate passes. These comparisons illustrate sensitivity to the estimator and reference population. They cannot establish the paper's GTEx values.

## Repeat the checks

The [verification script](../../tools/literature/ld_screen/verify.py) uses the original workbook, the [sample panel](https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel) named `population.panel`, and two exact study extracts. The reference checksums are in the script. `P193-S2-rsid.vcf.gz` covers chromosome 19 positions 7,614,471 through 7,627,190 in the [GRCh38 remap](https://1000genomes.s3.amazonaws.com/release/20130502/supporting/GRCh38_positions/ALL.chr19.phase3_shapeit2_mvncall_integrated_v3plus_nounphased.rsID.genotypes.GRCh38_dbSNP_no_SVs.vcf.gz). `phase3-xab2.vcf` contains the nine identifiers from [GRCh37](https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr19.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz). Different exports can differ bytewise. Use the screen command for your own panel.

```sh
python3 tools/literature/ld_screen/verify.py references java build/cli/omicsmatic-0.4.1.jar checks
python3 tools/literature/ld_screen/scale.py java build/cli/omicsmatic-0.4.1.jar synthetic
```

The regional control tests the eight queries against all 519 reference records, excluding three multiallelic sites and separating eight direct overlaps. Exact integer bit counts independently check 8,240 estimates. The scale test uses synthetic markers and labels across 22 chromosomes with pairwise missing genotypes. Neither control adds GWAS associations.
