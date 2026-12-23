# Calculate non-reference discordance from chromosome reports

**Check sample identities, the chromosome list and input order before interpreting results.** A sample with no informative calls gets a dash for NRD. A source value of 0.000 can mean either perfect agreement or no evidence. Never accept identity on the strength of that printed value alone.

The [UK Biobank paper](https://doi.org/10.1038/s41586-025-09272-9) and [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) describe genotype comparisons for sample QC. [Table S2, pages 6–7](https://github.com/UKBseq500k-methods/sb-ukb-tables/blob/f1a94561243e550e862b991a7500335074245679/Seven_Bridges_UKB_data_processing_supplementary_tables.pdf#page=7) names the Seven Bridges internal utility `parse_bcftools_stats` v0. It summarizes chromosome reports for SNPs and indels separately.

OmicsMatic implements that documented operation in Java. The [catalog supplement and checks](sevenbridges-nrd/RESULTS.json) link it to R047 and the original tool records. The internal parser, its output formatting, the private data and the [hosted workflows](sevenbridges-rheo.md) remain unverified. No hosted account is required for this command.

For the R047 array side, [convert PLINK genotypes to VCF](plink-vcf.md) in the source assembly. [Lift coordinates with the CrossMap 0.2.7 profile](array-liftover.md), check alleles against the target assembly and [sort and index the converted records](array-sort.md) before comparing them with sequencing calls.

[Review deCODE and Sanger QC](cohort-qc.md) for R047. Check the center before applying the 95% proper pairing threshold.

## Prepare the reports

To produce reports from indexed VCF or BCF pairs, use the [BCFtools 1.9 comparison](bcftools-concordance.md). It runs this Java aggregation automatically.

Work in a private directory. Supply existing bcftools 1.9 two-file stats reports with sample statistics enabled. The reported workflow used a reference FASTA, the filters `.,PASS`, SNP collapse, verbose output and matched sample IDs. Under SNP collapse, different alternate alleles can still match by genotype class. Confirm that the upstream comparisons use the intended shared markers, reference, harmonized IDs and the same order of input files. This command cannot check the underlying sites.

Make a tab-separated `reports.tsv`. Paths may be absolute or relative to this list. Reports may be plain text, gzip or BGZF. The following example uses the artificial controls from the verification steps below.

```tsv
chromosome	report
1	1.stats
2	2.stats
3	3.stats
```

Include each sample exactly once per listed chromosome. Disjoint groups on one chromosome are allowed. Avoid duplicate report contents and mixed chromosome spellings. Use letters, digits or underscore first, then letters, digits, underscore, dot, colon or hyphen, up to 256 characters. Separate different comparison pairs into different runs. A chromosome missing from the entire list cannot be detected.

```sh
java -jar omicsmatic.jar seven-bridges-qc nrd --input reports.tsv --out concordance --no-config --no-log
```

## Optional main-phase identity check

Use `--metrics` only for the main-phase array SNP comparison. For other comparisons such as Vanguard exome versus genome, use the report-only command above. Use the usual `seven-bridges-qc` metrics header and leave `nrd` as a dash in every row. Reports must cover exactly those samples whose phase 2 result is `PROCEED`. The other samples remain in the decision table.

```tsv
sample	freemix	double_error_fraction	coverage_15x	proper_pairs	min_length	nrd
edge	0	-	1	1	101	-
below	0	-	1	1	101	-
zero	0	-	1	1	101	-
grid	0	-	1	1	101	-
topup	0	-	0.94	1	101	-
```

```sh
java -jar omicsmatic.jar seven-bridges-qc nrd --input reports.tsv --metrics metrics.tsv --out decisions --no-config --no-log
```

Check `decisions.tsv` and `summary.tsv`. The phase 3 rule requires SNP NRD strictly below 2%. Of the example samples, `below` passes with 100 disagreements in 5,001 informative comparisons. `edge` fails with 1 in 50. Both display 2.000%. The sample `zero` lacks informative SNP calls, `grid` fails, and `topup` has yet to reach phase 3.

## Read the evidence

| Output | What to check |
| --- | --- |
| `chromosomes.tsv` | Six source counts, discordant and informative counts, NRD fraction, original percentage and reported dosage R² for each sample, chromosome and class. |
| `samples.tsv` | Counts summed across listed chromosomes, with NRD recomputed from the sums. The two source-only fields are left blank with a dash. |
| `concordance.tsv` | All 25 genotype counts per class for each chromosome and for the pooled comparison. The left genotype in each heading refers to the first input. |
| `sources.tsv` | Manifest line, chromosome, number of samples and SHA-256 of each report. The output manifest records the list and optional metrics digests. |
| `WARNINGS.md` and `analysis-status.json` | Read these first. A completed calculation can contain failed checks and missing evidence. |

The [bcftools 1.9 sample code](https://github.com/samtools/bcftools/blob/1.9/vcfstats.c#L1394-L1480) uses the three classes RR (reference), RA (heterozygous reference and alternate) and AA (same alternate). Sum the six off-diagonal cells within those classes for the discordant count. Add matched RA and matched AA to get the informative count. Divide discordant by informative for NRD. OmicsMatic compares integer counts against the threshold before rounding. It verifies these counts against both sample summaries and the printed percentage, allowing half a unit in the final decimal place.

The matrices retain different-alternate heterozygotes (`ALT_ALT`) and missing calls. Neither contributes to the per-sample ratio. Matched RR also contributes no evidence. The program ignores the separate overall NRDs and NRDi statistics. The chromosome pooling rule here is a count-based reconstruction, checked against a single original run across the same sites.

**SKIP3** means a required file is unavailable. Restore the indicated input. **FAIL2** means the inputs or options failed validation. Check the report version, GCsS, GCiS, GCTs and GCTi records, the chromosome list and the eligible sample set. Retry in a new directory. Failed or skipped calculations publish no partial tables.

## Repeat the checks

Use Python 3.10 or newer and the [verifier](../../tools/literature/sevenbridges_nrd/verify.py). Put `stats.a.vcf`, `stats.b.vcf`, `stats.chk` and `stats.B.chk` from the [bcftools 1.9 tests](https://github.com/samtools/bcftools/tree/1.9/test) in `source`. The verifier checks the four digests. Generation requires bcftools and HTSlib 1.9, bgzip, tabix and samtools. If they are unavailable, skip generation and use an existing verified control directory. The Java parser itself needs only the packaged JAR and Java 17 or newer.

```sh
python3 tools/literature/sevenbridges_nrd/verify.py --source source --out controls generate --bcftools /absolute/path/to/bcftools
python3 tools/literature/sevenbridges_nrd/verify.py --source source --out checked check --controls controls --jar omicsmatic.jar
```

The controls include the public all-sample and single-sample cases plus three artificial chromosomes and an independent run on their concatenation. The checker compares 1,200 matrix cells, both classes of sample summaries, source hashes and QC decisions. Run the two Java examples from inside `controls` with the JAR path adjusted as needed. Keep the listed filenames together.
